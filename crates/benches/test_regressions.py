import csv
import io
import json
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import planner_audit
import regressions


def shard(system='macOS', cpu='arm64'):
    features = {'candidate': None}
    if cpu == 'x86_64':
        features.update(avx_backend='simd-audit-avx', avx_fma='simd-audit-fma')
    meta = dict(platform=system, machine=cpu, revision='new', dirty_checkout=False,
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
    def test_twiddled_control_is_paired_in_the_same_checkout(self):
        builds, order = {}, []

        def prepare(harness, source, destination, env, shards, features, **kwargs):
            builds[destination.name] = (source, features)
            destination.mkdir()
            (destination / shards[0]).write_text(features)
            return destination

        def measure(binary, sizes, *args, reusable_trial=None):
            name = binary.parent.name
            self.assertIsNotNone(reusable_trial)
            order.append((reusable_trial, name))
            times = (20, 10) if name.startswith('twiddled_') else (15, 10)
            return {(n, p, d): times for n in sizes for p in ('f32', 'f64')
                    for d in ('forward', 'inverse')}

        with TemporaryDirectory() as tmp:
            output = Path(tmp) / 'layouts.json'
            argv = ['planner_audit.py', '--source', tmp, '--sizes', '21,27', '--trials', '2',
                    '--single-binary', '--reusable', '--twiddled-control', '--output', str(output),
                    '--save-binaries', str(Path(tmp) / 'bin'),
                    '--variant', 'avx_backend', '--variant', 'avx_fma']
            with patch('sys.argv', argv), redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()), \
                    patch.multiple(planner_audit, prepare=prepare, measure=measure, command=lambda *a, **kw: ''):
                planner_audit.main()
            doc = json.loads(output.read_text())
            for name, (_, features) in builds.items():
                self.assertEqual((Path(tmp) / 'bin' / name).read_text(), features)
        self.assertNotIn('regression', doc['metadata'])
        self.assertNotIn('previous_reusable', doc)
        self.assertEqual(len(builds), 6)
        for name in ('candidate', 'avx_backend', 'avx_fma'):
            control = 'twiddled_' + name
            source, features = builds[name]
            self.assertEqual(builds[control][0], source)
            self.assertEqual(set(builds[control][1].split(',')),
                             set(features.split(',')) | {'monarch-butterfly/planner-audit-twiddled'})
            self.assertEqual(order.index((0, control)), order.index((0, name)) + 1)
            self.assertEqual(order.index((1, name)), order.index((1, control)) + 1)
        cases = list(planner_audit.focused_comparison(doc, 'twiddled_reusable'))
        self.assertEqual(len(cases), 24)
        self.assertTrue(all(ratios == (0.75, 1, 1.5) for _, ratios, _ in cases))

    def test_focused_comparison_pairs_both_libraries_by_trial(self):
        doc = shard()
        for row, ns, reference in zip(doc['reusable'], (105, 100, 240), (10, 60, 40)):
            row.update(monarch_ns=ns, rustfft_ns=reference)
        rows = {case: (ratios, slower) for case, ratios, slower in planner_audit.focused_comparison(doc)}
        self.assertEqual(len(rows), 8)
        # Previous trials are stored in reverse order. Ratios use matched trial IDs.
        self.assertEqual(rows['candidate', 8, 'f32', 'forward'], ((1.05, 2, 6), 1))

    def test_target_detection_includes_kernel_edits(self):
        with TemporaryDirectory() as tmp:
            old, new = Path(tmp) / 'old', Path(tmp) / 'new'
            for root in (old, new):
                (root / 'crates/benches').mkdir(parents=True)
            script = 'crates/benches/analyze_families.py'
            (old / script).write_text('def planner(n, p): return "original"')
            (new / script).write_text('def planner(n, p, interleaved):\n'
                                      '    return "new" if interleaved and n == 12 and p == "f64" else "original"')
            with patch.object(regressions, 'command', side_effect=['old', '27,53-54\n\n18,27', '']) as git:
                meta = regressions.comparison_metadata(new, old)
            self.assertEqual(git.call_args_list[1].args[0][-1], 'old..HEAD')
            self.assertEqual(meta['plan_changes'], [12])
            self.assertEqual(meta['declared_sizes'], [18, 27, 53, 54])

    def test_alternating_runs_use_the_same_features_and_distinct_sources(self):
        argv = ['planner_audit.py', '--source', 'new', '--regression-baseline', 'old',
                '--variant', 'split_base', '--variant', 'avx_backend', '--variant', 'avx_fma',
                '--reusable', '--sizes', '12', '--output', 'unused.json']
        builds, order = {}, []

        def prepare(harness, source, destination, env, shards, features, **kwargs):
            builds[destination.name] = (source.name, features)
            return destination

        def measure(binary, *args, reusable_trial=None):
            name = binary.parent.name
            if reusable_trial is None:
                self.assertFalse(name.startswith('previous_'))
            else:
                order.append((reusable_trial, name))
            return {}

        with patch('sys.argv', argv), patch.object(regressions, 'comparison_metadata'), \
                patch.multiple(planner_audit, prepare=prepare, measure=measure,
                               command=lambda *a, **kw: '', save_results=lambda *a: None), \
                redirect_stderr(io.StringIO()):
            planner_audit.main()
        self.assertNotIn('previous_split_base', builds)
        for name in ('candidate', 'avx_backend', 'avx_fma'):
            previous = 'previous_' + name
            self.assertEqual(builds[name][0], 'new')
            self.assertEqual(builds[previous], ('old', builds[name][1]))
            for trial in range(3):
                first, second = (previous, name) if trial % 2 else (name, previous)
                self.assertEqual(order.index((trial, second)), order.index((trial, first)) + 1)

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
