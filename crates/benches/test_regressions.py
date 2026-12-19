import csv
import io
import json
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import scorecard
import sweep
import regressions


def shard(system='macOS', cpu='arm64'):
    features = {'candidate': None}
    if cpu == 'x86_64':
        features.update(candidate='simd-audit-sse2', avx_backend='simd-audit-avx', avx_fma='simd-audit-fma')
    meta = dict(automatic_x86=True, platform=system, machine=cpu, revision='new', dirty_checkout=False,
                regression=dict(revision='old', dirty_checkout=False, plan_changes=[8], declared_sizes=[]),
                trials=3, rounds=3, budget_ms=5, harness_lock_sha256='lock', rustflags='native',
                sizes=[8, 17], reusable_reference='process_immutable_with_scratch',
                variants={k: dict(sizes=[8, 17], feature=v) for k, v in features.items()})
    samples, previous = [], []
    for build in features:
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
        for system, machine, lengths in [('darwin', 'arm64', [10, 10, 3]), ('linux', 'x86_64', [20, 3])]:
            with self.subTest(system=system), TemporaryDirectory() as tmp:
                (Path(tmp) / 'Cargo.toml').write_text('[features]\nsimd-audit-sse2 = []\n')
                args = ['sweep.py', '--sizes', '1-23', '--baseline', tmp, '--output', tmp]
                with patch('sys.argv', args), patch('sys.platform', system), \
                        patch('platform.machine', return_value=machine), \
                        patch.object(sweep, 'run_group') as run, \
                        patch.multiple(sweep, prepare=lambda src, dst: src,
                                       comparison_metadata=lambda *a: {}, command=lambda *a, **kw: '',
                                       focused_comparison=lambda *a: []), redirect_stdout(io.StringIO()):
                    sweep.main()
                batches = [call.args[2] for call in run.call_args_list]
                self.assertEqual(list(map(len, batches)), lengths)
                self.assertEqual([n for batch in batches for n in batch], list(range(1, 24)))

    def test_layout_preserves_binaries_from_each_batch(self):
        def build_batch(work, builds, sizes, *args):
            for binary in builds:
                (work / binary).write_text(str(sizes))

        with TemporaryDirectory() as tmp:
            args = ['sweep.py', '--sizes', '1-22', '--twiddled', '--output', tmp]
            with patch('sys.argv', args), patch('sys.platform', 'linux'), patch.multiple(
                    sweep, prepare=lambda src, dst: src, run_group=build_batch,
                    command=lambda *a, **kw: '', focused_comparison=lambda *a: []), redirect_stdout(io.StringIO()):
                sweep.main()
            for binary in ('candidate', 'twiddled_candidate'):
                for batch in (list(range(1, 21)), [21, 22]):
                    path = Path(tmp) / 'bin' / f'{batch[0]}-{batch[-1]}' / binary
                    self.assertEqual(path.read_text(), str(batch))

    def test_paired_builds(self):
        for mode in ('baseline', 'twiddled', 'scheduled', 'cost'):
            layout = mode == 'twiddled'
            with self.subTest(mode=mode), TemporaryDirectory() as tmp:
                builds, order = {}, []

                def build(harness, target, output, sizes, features):
                    builds[output.name] = harness, features
                    output.touch()

                def measure(binary, name, trial):
                    order.append((trial, binary.name))
                    for n in [21, 27]:
                        for p in ('f32', 'f64'):
                            for d in ('forward', 'inverse'):
                                yield dict(size=n, precision=p, direction=d, trial=trial + 1,
                                           implementation=name, monarch_ns=15, rustfft_ns=10)

                path = Path(tmp)
                (path / 'old').mkdir()
                (path / 'old/Cargo.toml').write_text('simd-audit-sse2 = []')
                args = ['sweep.py', '--sizes', '21,27', '--trials', '2', '--output', tmp]
                args.append('--' + mode)
                if mode == 'baseline':
                    args.append(str(path / 'old'))
                with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                        patch.multiple(sweep, prepare=lambda src, dst: src, build=build, measure=measure,
                                       comparison_metadata=lambda *a: {}, command=lambda *a, **kw: ''), \
                        redirect_stdout(io.StringIO()):
                    sweep.main()
                doc = json.loads((path / 'results.json').read_text())
                self.assertEqual(len(builds), 6)
                for name in ('candidate', 'avx_backend', 'avx_fma'):
                    control = ('twiddled_' if layout else 'previous_') + name
                    source, features = builds[name]
                    self.assertEqual(source, sweep.ROOT)
                    if layout:
                        self.assertEqual(features[-1], 'planner-audit-coprime')
                        self.assertEqual(builds[control], (source, features[:-1] + ['planner-audit-twiddled']))
                        self.assertTrue((path / 'bin' / control).exists())
                    elif mode == 'cost':
                        backend = [regressions.IMPLEMENTATIONS[name]]
                        self.assertEqual(features, backend)
                        self.assertEqual(builds[control], (source, backend + ['planner-audit-standard']))
                        scorecard.check_schedule(doc['metadata'], False, cost=True)
                    elif mode == 'scheduled':
                        backend = [regressions.IMPLEMENTATIONS[name]]
                        self.assertEqual(features, backend + ['simd-audit-scheduled'])
                        self.assertEqual(builds[control], (source, backend + ['simd-audit-interleaved']))
                        scorecard.check_schedule(doc['metadata'], True)
                    else:
                        self.assertEqual(builds[control], ((path / 'old').resolve(), features))
                    self.assertEqual(order.index((0, control)), order.index((0, name)) + 1)
                    self.assertEqual(order.index((1, name)), order.index((1, control)) + 1)
                key = 'twiddled_reusable' if layout else 'previous_reusable'
                self.assertEqual(len(list(sweep.focused_comparison(doc, key))), 24)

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
                '    return shared(n, precision, interleaved)\n'
            )
            prior = regressions.plans(old)
            current = regressions.plans(sweep.ROOT)
            changed = {n for n in current if prior[n] != current[n]}
            self.assertEqual(changed, {116})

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

    def test_sse_override_is_required_for_new_x86_artifacts(self):
        doc = shard('Linux', 'x86_64')
        doc['metadata']['variants']['candidate']['feature'] = None
        with self.assertRaisesRegex(ValueError, 'unexpected feature'):
            list(regressions.paired_cases(doc, 'new', 'old'))
        del doc['metadata']['automatic_x86']
        self.assertEqual(len(list(regressions.paired_cases(doc, 'new', 'old'))), 24)

    def test_cost_metadata_requires_an_explicit_pair(self):
        scorecard.check_schedule(dict(candidate_feature='planner-audit-cost', control_feature=None),
                                 False, cost=True)
        for meta in [dict(control_feature='planner-audit-standard'),
                     dict(candidate_feature='planner-audit-cost', control_feature='planner-audit-standard'),
                     dict(candidate_feature=None, control_feature=None)]:
            with self.assertRaises(ValueError):
                scorecard.check_schedule(meta, False, cost=True)

    def test_cost_scorecard_requires_standard_control_on_same_commit(self):
        cases = {(n, p, d) for n in (8, 17) for p in ('f32', 'f64') for d in ('forward', 'inverse')}
        with TemporaryDirectory() as tmp, patch.object(regressions, 'CASES', cases), patch.object(scorecard, 'CASES', cases):
            root = Path(tmp)
            for system, cpu in [('macOS', 'arm64'), ('Linux', 'aarch64'), ('Linux', 'x86_64')]:
                path = root / cpu
                path.mkdir()
                doc = shard(system, cpu)
                doc['metadata']['regression']['revision'] = 'new'
                doc['metadata'].update(candidate_feature=None, control_feature='planner-audit-standard')
                (path / 'results.json').write_text(json.dumps(doc))
            self.assertEqual(len(scorecard.collect(root, 'new', cost=True)), 5)
            rows, _, _ = regressions.collect(root, 'new', 'new', cost=True)
            self.assertEqual(rows['SSE2'][8, 'f32', 'forward']['ratio'], 0.5)
            with self.assertRaisesRegex(ValueError, 'same commit'):
                regressions.collect(root, 'new', 'old', cost=True)
            with self.assertRaisesRegex(ValueError, 'candidate feature'):
                scorecard.collect(root, 'new', scheduled=True)
            with self.assertRaisesRegex(ValueError, 'control feature'):
                scorecard.collect(root, 'new')
            doc['metadata']['control_feature'] = 'simd-audit-interleaved'
            (path / 'results.json').write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, 'standard scheduler'):
                regressions.collect(root, 'new', 'new', cost=True)
            with self.assertRaisesRegex(ValueError, 'standard scheduler'):
                scorecard.collect(root, 'new', cost=True)

    def test_scheduled_scorecard_requires_matching_shards(self):
        cases = {(n, p, d) for n in (8, 17) for p in ('f32', 'f64') for d in ('forward', 'inverse')}
        with TemporaryDirectory() as tmp, patch.object(regressions, 'CASES', cases), patch.object(scorecard, 'CASES', cases):
            root = Path(tmp)
            for system, cpu in [('macOS', 'arm64'), ('Linux', 'aarch64'), ('Linux', 'x86_64')]:
                path = root / cpu
                path.mkdir()
                doc = shard(system, cpu)
                doc['metadata']['regression']['revision'] = 'new'
                doc['metadata']['candidate_feature'] = 'simd-audit-scheduled'
                (path / 'results.json').write_text(json.dumps(doc))
            self.assertEqual(len(scorecard.collect(root, 'new', scheduled=True)), 5)
            self.assertEqual(len(regressions.collect(root, 'new', 'new', scheduled=True)[0]), 5)
            with self.assertRaisesRegex(ValueError, 'different commits'):
                regressions.collect(root, 'new', 'new')
            with self.assertRaisesRegex(ValueError, 'same commit'):
                regressions.collect(root, 'new', 'old', scheduled=True)
            del doc['metadata']['candidate_feature']
            (path / 'results.json').write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, 'candidate feature'):
                scorecard.collect(root, 'new', scheduled=True)
            with self.assertRaisesRegex(ValueError, 'candidate feature'):
                regressions.collect(root, 'new', 'new', scheduled=True)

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
