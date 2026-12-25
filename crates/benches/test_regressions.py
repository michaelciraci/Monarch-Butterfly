import csv
import io
import json
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import scorecard
import sweep
import regressions


def shard(system='macOS', cpu='arm64'):
    flags = {'candidate': ''}
    if cpu == 'x86_64':
        flags = regressions.IMPLEMENTATIONS
    meta = dict(platform=system, machine=cpu, revision='new', dirty_checkout=False,
                regression=dict(revision='old', dirty_checkout=False, plan_changes=[8], declared_sizes=[]),
                trials=3, rounds=3, budget_ms=5, harness_lock_sha256='lock', rustflags='native',
                sizes=[8, 17], reusable_reference='process_immutable_with_scratch',
                variants={k: dict(sizes=[8, 17], flags=v) for k, v in flags.items()})
    samples, previous = [], []
    for build in flags:
        for n in meta['sizes']:
            for p in ('f32', 'f64'):
                for d in ('forward', 'inverse'):
                    for trial, base in enumerate([100, 1000, 200], 1):
                        case = dict(implementation=build, size=n, precision=p, direction=d, trial=trial)
                        previous.append(dict(case, monarch_ns=base, rustfft_ns=20))
                        # A 50% improvement at 8, 12% slowdown everywhere else.
                        samples.append(dict(case, monarch_ns=base * (0.5 if n == 8 else 1.12), rustfft_ns=80))
    return dict(metadata=meta, reusable=samples, previous_reusable=previous[::-1])


class RegressionReport(unittest.TestCase):
    def test_scorecard_batches_cover_all_requested_sizes(self):
        for system, machine, lengths in [('darwin', 'arm64', [20, 3]), ('linux', 'x86_64', [20, 3])]:
            with self.subTest(system=system), TemporaryDirectory() as tmp:
                args = ['sweep.py', '--sizes', '1-23', '--baseline', tmp, '--output', tmp]
                with patch('sys.argv', args), patch('sys.platform', system), \
                        patch('platform.machine', return_value=machine), \
                        patch.object(sweep, 'run_group') as run, \
                        patch.multiple(sweep, prepare=lambda src, dst: src,
                                       backend_flags=lambda name, flags, target: 'flags for ' + name,
                                       comparison_metadata=lambda *a: {}, host=dict, command=lambda *a, **kw: '',
                                       focused_comparison=lambda *a: [], reusable_trials=lambda *a: {}), redirect_stdout(io.StringIO()):
                    sweep.main()
                batches = [call.args[2] for call in run.call_args_list]
                self.assertEqual(list(map(len, batches)), lengths)
                self.assertEqual([n for batch in batches for n in batch], list(range(1, 24)))

    def test_paired_builds(self):
        with TemporaryDirectory() as tmp:
            builds, order = {}, []

            def build(harness, target, output, sizes, flags, triple=None):
                builds[output.name] = harness, flags

            def measure(binary, name, trial, reference='auto'):
                if reference == 'auto':
                    order.append((trial, binary.name))
                for n in [21, 27]:
                    for p in ('f32', 'f64'):
                        for d in ('forward', 'inverse'):
                            yield dict(size=n, precision=p, direction=d, trial=trial + 1,
                                       implementation=name, monarch_ns=15, rustfft_ns=10)

            path = Path(tmp)
            (path / 'old').mkdir()
            args = ['sweep.py', '--sizes', '21,27', '--trials', '2', '--output', tmp,
                    '--baseline', str(path / 'old')]
            with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                    patch.multiple(sweep, prepare=lambda src, dst: src,
                                       backend_flags=lambda name, flags, target: 'flags for ' + name, build=build, measure=measure,
                                   comparison_metadata=lambda *a: {}, host=dict, command=lambda *a, **kw: ''), \
                    redirect_stdout(io.StringIO()):
                sweep.main()
            doc = json.loads((path / 'results.json').read_text())
            self.assertEqual(len(doc['rustfft_sse']), 16)
            self.assertEqual(len(builds), 6)
            for name in ('candidate', 'avx_backend', 'avx_fma'):
                control = 'previous_' + name
                source, flags = builds[name]
                self.assertEqual(source, sweep.ROOT)
                self.assertEqual(flags, 'flags for ' + name)
                self.assertEqual(builds[control], ((path / 'old').resolve(), flags))
                self.assertEqual(order.index((0, control)), order.index((0, name)) + 1)
                self.assertEqual(order.index((1, name)), order.index((1, control)) + 1)
            self.assertEqual(len(list(sweep.focused_comparison(doc))), 24)

    def test_flags_must_select_the_backend(self):
        def command(args):
            features = {'x86-64': [], '+avx': ['avx'], 'native': ['avx', 'fma']}
            enabled = features[args[-3].rpartition('=')[2]]
            return '\n'.join(['target_arch="x86_64"'] + [f'target_feature="{f}"' for f in enabled])

        with patch.object(regressions, 'command', command):
            for name, extra in regressions.IMPLEMENTATIONS.items():
                flags = regressions.backend_flags(name, '-C target-cpu=native')
                self.assertEqual(flags, ('-C target-cpu=native ' + extra).strip())
            with self.assertRaisesRegex(ValueError, 'avx_fma'):
                regressions.backend_flags('avx_fma', '-C target-cpu=x86-64')

    def test_build_here_and_run_elsewhere(self):
        def build(harness, target, output, sizes, flags, triple=None):
            self.assertEqual(triple, 'x86_64-apple-darwin')
            output.write_text(json.dumps(sizes))

        def measure(binary, name, trial, reference='auto'):
            for n in json.loads(binary.read_text()):
                for p in ('f32', 'f64'):
                    for d in ('forward', 'inverse'):
                        yield dict(size=n, precision=p, direction=d, trial=trial + 1,
                                   implementation=name, monarch_ns=15, rustfft_ns=10)

        with TemporaryDirectory() as tmp:
            built, out = Path(tmp) / 'built', Path(tmp) / 'out'
            args = ['sweep.py', '--sizes', '1-23', '--baseline', tmp, '--output', str(built),
                    '--build', 'x86_64-apple-darwin']
            with patch('sys.argv', args), patch.dict('os.environ', RUSTFLAGS='-C target-cpu=skylake'), \
                    patch.multiple(sweep, prepare=lambda src, dst: src, build=build,
                                   backend_flags=lambda name, flags, target: name,
                                   comparison_metadata=lambda *a: {}, command=lambda *a, **kw: ''), \
                    redirect_stderr(io.StringIO()):
                sweep.main()
            for machine in ('arm64', 'x86_64'):
                with patch('sys.argv', ['sweep.py', '--run', str(built), '--output', str(out)]), \
                        patch.multiple(sweep, measure=measure, host=lambda: dict(machine=machine)), \
                        redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                    if machine == 'arm64':
                        with self.assertRaisesRegex(ValueError, 'cannot run'):
                            sweep.main()
                        continue
                    sweep.main()
            doc = json.loads((out / 'results.json').read_text())
            self.assertEqual(doc['metadata']['machine'], 'x86_64')
            self.assertEqual(len(doc['reusable']), 23 * 4 * 3 * 3)
            self.assertEqual(len(doc['rustfft_sse']), 23 * 4 * 3)

    def test_single_backend_sweep(self):
        for backends, code in [('fma', None), ('avx512', 2)]:
            with self.subTest(backends=backends), TemporaryDirectory() as tmp:
                args = ['sweep.py', '--sizes', '8', '--baseline', tmp, '--output', tmp, '--backends', backends]
                with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                        patch.object(sweep, 'run_group') as run, \
                        patch.multiple(sweep, prepare=lambda src, dst: src,
                                       backend_flags=lambda name, flags, target: 'flags for ' + name,
                                       comparison_metadata=lambda *a: {}, host=dict, command=lambda *a, **kw: '',
                                       focused_comparison=lambda *a: []), \
                        redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                    if code:
                        with self.assertRaises(SystemExit):
                            sweep.main()
                        continue
                    sweep.main()
                self.assertEqual(list(run.call_args.args[1]), ['avx_fma', 'previous_avx_fma'])
                self.assertIsNone(run.call_args.args[6])

    def test_partial_backends(self):
        cases = {(n, p, d) for n in (8, 17) for p in ('f32', 'f64') for d in ('forward', 'inverse')}
        doc = shard('macOS', 'x86_64')
        for name in ('candidate', 'avx_backend'):
            del doc['metadata']['variants'][name]
        for key in ('reusable', 'previous_reusable'):
            doc[key] = [r for r in doc[key] if r['implementation'] == 'avx_fma']
        with TemporaryDirectory() as tmp, patch.object(regressions, 'CASES', cases):
            root = Path(tmp)
            (root / 'intel').mkdir()
            (root / 'intel/results.json').write_text(json.dumps(doc))
            results = regressions.collect(root, 'new', 'old')
            self.assertEqual(list(results[0]), ['AVX+FMA'])
            with redirect_stdout(io.StringIO()) as output:
                regressions.report(root, 'new', 'old', *results)
            self.assertNotIn('NEON', output.getvalue())

    def test_focused_comparison_pairs_both_libraries_by_trial(self):
        doc = shard()
        for row, ns, reference in zip(doc['reusable'], (105, 100, 240), (10, 60, 40)):
            row.update(monarch_ns=ns, rustfft_ns=reference)
        rows = {case: (ratios, slower) for case, ratios, slower in sweep.focused_comparison(doc)}
        self.assertEqual(len(rows), 8)
        # Previous trials are stored in reverse order. Ratios use matched trial IDs.
        self.assertEqual(rows['candidate', 8, 'f32', 'forward'], ((1.05, 2, 6), 1))

    def test_target_detection_includes_kernel_edits(self):
        with TemporaryDirectory() as tmp:
            old, new = Path(tmp) / 'old', Path(tmp) / 'new'
            for root in (old, new):
                (root / 'crates/benches').mkdir(parents=True)
            script = 'crates/benches/analyze_families.py'
            (old / script).write_text('def planner(n, p, interleaved): return "original"')
            (new / script).write_text('def planner(n, p, interleaved):\n'
                                      '    return "new" if interleaved and n == 12 and p == "f64" else "original"')
            with patch.object(regressions, 'command', side_effect=['old', '27,53-54\n\n18,27', '']) as git:
                meta = regressions.comparison_metadata(new, old)
            self.assertEqual(git.call_args_list[1].args[0][-1], 'old..HEAD')
            self.assertEqual(meta['plan_changes'], [12])
            self.assertEqual(meta['declared_sizes'], [18, 27, 53, 54])

    def test_backend_only_changes_are_targeted(self):
        with TemporaryDirectory() as tmp:
            old = Path(tmp)
            script = old / 'crates/benches/analyze_families.py'
            script.parent.mkdir(parents=True)
            script.write_text(
                'from analyze_families import planner as shared\n'
                'PREFER_SPLIT = {("SSE2", "f32"): {116}}\n'
                'def planner(n, precision, interleaved, backend=None):\n'
                '    if n in PREFER_SPLIT.get((backend, precision), ()):\n'
                '        return "composite"\n'
                '    return shared(n, precision, interleaved, backend)\n'
            )
            prior = regressions.plans(old)
            current = regressions.plans(sweep.ROOT)
            changed = {n for n in current if prior[n] != current[n]}
            self.assertEqual(changed, {116})

    def test_packed_rader_targets(self):
        plans = regressions.plans(sweep.ROOT)
        selected = {n: {i for i, label in enumerate(labels) if label == 'packed-rader'}
                    for n, labels in plans.items() if 'packed-rader' in labels}
        self.assertEqual(selected, {n: {1, 3, 5, 9, 11} for n in (149, 173)})
        for n in (83, 107, 149):
            self.assertEqual(set(plans[n][::2]), {'compact-prime'})
        for n in (167, 173, 179):
            self.assertEqual(plans[n][2:8:2], ('padded-rader', 'padded-rader', 'compact-prime'))

    def test_good_thomas_pair_targets(self):
        plans = regressions.plans(sweep.ROOT)
        selected = {n: {i for i, label in enumerate(labels) if label == 'good-thomas-pair'}
                    for n, labels in plans.items() if 'good-thomas-pair' in labels}
        lengths = (74, 82, 86, 94, 106, 118, 122, 134, 142, 146, 158, 166, 178, 194)
        self.assertEqual(selected, {n: set(range(2, 8)) for n in lengths})

    def test_large_prime_composite_targets(self):
        plans = regressions.plans(sweep.ROOT)
        selected = {n: {i for i, label in enumerate(labels) if label == 'interleaved-composite'}
                    for n, labels in plans.items() if 'interleaved-composite' in labels}
        expected = {n: set(range(2, 8)) for n in (148, 164, 172, 188)}
        expected.update({n: {3} for n in (111, 123, 129, 141, 159, 177, 183)})
        self.assertEqual(selected, expected)

    def test_pair_by_trial_then_take_median(self):
        doc = shard()
        # Paired ratios 1.05, 0.1, 1.2. Dividing the two medians gives 0.525.
        for row, ns in zip(doc['reusable'], (105, 100, 240)):
            row['monarch_ns'] = ns
        case = next(regressions.paired_cases(doc, 'new', 'old'))
        self.assertEqual(case['ratio'], 1.05)
        self.assertEqual((case['over_5'], case['over_10']), (1, 1))
        self.assertEqual(regressions.summarize([case], 3)['over_5'], 0)

    def test_thresholds_and_consistency(self):
        doc = shard()
        for row, ns in zip(doc['reusable'], (105, 1100, 224)):
            row['monarch_ns'] = ns
        case = next(regressions.paired_cases(doc, 'new', 'old'))
        counts = regressions.summarize([case], 3)
        self.assertEqual((case['over_5'], case['over_10']), (2, 1))
        self.assertEqual((counts['over_5'], counts['over_10'], counts['all_over_5']), (1, 0, 0))

    def test_invalid_baseline(self):
        for key, value in [('revision', 'wrong'), ('dirty_checkout', True)]:
            doc = shard()
            doc['metadata']['regression'][key] = value
            with self.assertRaisesRegex(ValueError, 'clean checkouts'):
                list(regressions.paired_cases(doc, 'new', 'old'))
        for error in ('duplicate', 'missing', 'invalid'):
            doc = shard()
            samples = doc['previous_reusable']
            if error == 'duplicate':
                samples.append(samples[0])
            elif error == 'missing':
                samples.pop()
            else:
                samples[0]['monarch_ns'] = float('nan')
            with self.assertRaisesRegex(ValueError, error):
                list(regressions.paired_cases(doc, 'new', 'old'))

    def test_x86_artifacts_need_the_sse2_flags(self):
        doc = shard('Linux', 'x86_64')
        doc['metadata']['variants']['candidate']['flags'] = ''
        with self.assertRaisesRegex(ValueError, 'unexpected flags'):
            list(regressions.paired_cases(doc, 'new', 'old'))

    def test_reject_same_revision_or_planner_overrides(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaisesRegex(ValueError, 'different commits'):
                regressions.collect(root, 'new', 'new')
            doc = shard()
            doc['metadata']['control_feature'] = 'historical'
            (root / 'arm').mkdir()
            (root / 'arm/results.json').write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, 'planner overrides'):
                scorecard.collect(root, 'new')
            with self.assertRaisesRegex(ValueError, 'planner overrides'):
                regressions.collect(root, 'new', 'old')

    def test_report_keeps_other_lengths_visible(self):
        cases = {(n, p, d) for n in (8, 17) for p in ('f32', 'f64') for d in ('forward', 'inverse')}
        with TemporaryDirectory() as tmp, patch.object(regressions, 'CASES', cases):
            root = Path(tmp)
            for system, cpu in [('macOS', 'arm64'), ('Linux', 'aarch64'), ('Linux', 'x86_64')]:
                path = root / cpu
                path.mkdir()
                (path / 'results.json').write_text(json.dumps(shard(system, cpu)))
            rows, sizes, trials = regressions.collect(root, 'new', 'old')
            output = io.StringIO()
            with redirect_stdout(output):
                regressions.report(root, 'new', 'old', rows, sizes, trials)
            self.assertIn('+12.00%', output.getvalue())
            with (root / 'regression-cases.csv').open() as file:
                details = list(csv.DictReader(file))
            self.assertEqual(len(details), 40)
            self.assertEqual(details[0]['size'], '17')
            with (root / 'regressions.csv').open() as file:
                stats = list(csv.DictReader(file))
            total, other = stats[-2:]
            self.assertAlmostEqual(float(total['time_ratio']), (0.5 * 1.12) ** 0.5)
            self.assertEqual(other['cases'], '20')
            self.assertEqual(other['all_over_10'], '20')
            rows, sizes, trials = regressions.collect(root, 'new', 'old', [17])
            self.assertTrue(all(r['targeted'] for r in rows['AVX'].values()))
            self.assertIsNone(regressions.summarize([], trials)['time_ratio'])
            doc = shard()
            doc['metadata']['trials'] = 4
            (root / 'arm64' / 'results.json').write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, 'inconsistent'):
                regressions.collect(root, 'new', 'old')
