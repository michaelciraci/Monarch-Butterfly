import io
import json
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import quick
from analyze_families import factors, INTERLEAVED_SIZES, planner


class FocusedBenchmarks(unittest.TestCase):
    def test_pair_by_trial_and_keep_references_separate(self):
        launches = []

        def measure(binary, name, trial, reference):
            launches.append((reference, trial, name))
            for precision in ('f32', 'f64'):
                for direction in ('forward', 'inverse'):
                    times = [105, 100, 240] if name == 'narrow' else [100, 1000, 200]
                    yield dict(implementation=name, size=88, precision=precision, direction=direction,
                               trial=trial + 1, monarch_ns=times[trial],
                               rustfft_ns=100 if reference == 'auto' else 200)

        with TemporaryDirectory() as tmp:
            out = Path(tmp) / 'quick.json'
            args = ['quick.py', '--columns', '--sizes', '88', '--trials', '3', '--output', str(out)]
            with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                    patch.object(quick, 'build') as build, patch.object(quick, 'measure', measure), \
                    redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual(build.call_count, 2)
            doc = json.loads(out.read_text())
            self.assertEqual(doc['variants']['default']['features'], ['simd-audit-sse2', 'planner-audit-four'])
            self.assertEqual(doc['variants']['narrow']['features'], ['simd-audit-sse2', 'planner-audit-columns'])
            self.assertEqual(launches[2:4], [('auto', 1, 'narrow'), ('auto', 1, 'default')])
            self.assertEqual(set(doc['references']), {'sse', 'auto'})
            for reference, rows in doc['references'].items():
                cases = dict(quick.compare(rows[::-1], doc['variants'], 3))
                self.assertEqual(len(cases), 4)
                self.assertEqual(cases[88, 'f64', 'forward'], [2, 1.05, 1.05] if reference == 'auto'
                                 else [1, 0.525, 1.05])
                with self.assertRaisesRegex(ValueError, 'missing'):
                    list(quick.compare(rows[:-1], doc['variants'], 3))

    def test_arm_column_controls(self):
        for machine in ('arm64', 'aarch64'):
            with self.subTest(machine=machine), TemporaryDirectory() as tmp:
                args = ['quick.py', '--columns', '--output', str(Path(tmp) / 'quick.json')]
                with patch('sys.argv', args), patch('platform.machine', return_value=machine), \
                        patch.object(quick, 'build') as build, patch.object(quick, 'measure', return_value=[]), \
                        patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                    quick.main()
                self.assertEqual([call.args[-1] for call in build.call_args_list],
                                 [['planner-audit-four'], ['planner-audit-columns']])
                self.assertTrue({153, 161, 187}.issubset(build.call_args.args[-2]))

    def test_rader_sample_covers_both_sides_of_cost_threshold(self):
        with TemporaryDirectory() as tmp:
            args = ['quick.py', '--rader', '--output', str(Path(tmp) / 'quick.json')]
            with patch('sys.argv', args), patch.object(quick, 'build') as build, \
                    patch.object(quick, 'measure', return_value=[]), patch.object(quick, 'report'), \
                    redirect_stdout(io.StringIO()):
                quick.main()
            sizes = build.call_args.args[-2]
            self.assertTrue({17, 109, 137, 181}.issubset(sizes))
            self.assertTrue(all(len(factors(n)) == 1 and n - 1 in INTERLEAVED_SIZES for n in sizes))
            self.assertEqual({planner(n, 'f32', True) for n in sizes},
                             {'odd-butterfly', 'interleaved-rader'})
            self.assertEqual([call.args[-2:] for call in build.call_args_list],
                             [(sizes, ['planner-audit-prime-control']),
                              (sizes, ['planner-audit-rader'])])

    def test_planner_families(self):
        for n in (136, 152, 184):
            self.assertEqual(planner(n, 'f32', True), 'interleaved-mixed')
        for n in (61, 73, 109, 137, 181, 199):
            self.assertEqual(planner(n, 'f64', True), 'interleaved-rader')
            self.assertNotEqual(planner(n, 'f64', False), 'interleaved-rader')
        for n in (17, 67, 107):
            self.assertEqual(planner(n, 'f64', True), 'odd-butterfly')

    def test_portable_rows_balance_launch_order_and_pair_against_intrinsics(self):
        launches = []
        def measure(binary, name, trial, reference):
            launches.append(name)
            for precision in ('f32', 'f64'):
                for direction in ('forward', 'inverse'):
                    yield dict(implementation=name, size=64, precision=precision, direction=direction,
                               trial=trial + 1, monarch_ns={'default': 10, 'unrolled': 12, 'from_fn': 8, 'loop': 7}[name],
                               rustfft_ns=20)

        with TemporaryDirectory() as tmp:
            out = Path(tmp) / 'quick.json'
            args = ['quick.py', '--portable', '--sizes', '64', '--output', str(out)]
            with patch('sys.argv', args), patch('platform.machine', return_value='arm64'), \
                    patch.object(quick, 'build') as build, patch.object(quick, 'measure', measure), \
                    redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual([call.args[-1] for call in build.call_args_list],
                             [['simd-audit-interleaved'], ['simd-audit-portable'], ['simd-audit-portable-from-fn'],
                              ['simd-audit-portable-loop']])
            self.assertEqual(len(launches), 16)
            orders = [launches[i:i+4] for i in range(0, 16, 4)]
            for group in [*orders, *zip(*orders)]:
                self.assertEqual(set(group), {'default', 'unrolled', 'from_fn', 'loop'})
            self.assertEqual(len({pair for order in orders for pair in zip(order, order[1:])}), 12)
            doc = json.loads(out.read_text())
            cases = dict(quick.compare(doc['references']['auto'], doc['variants'], doc['trials']))
            self.assertEqual(cases[64, 'f64', 'inverse'], [0.5, 0.6, 1.2, 0.4, 0.8, 0.35, 0.7])

    def test_square_layouts_pair_each_change_against_the_loop(self):
        roots = ['simd-audit-twiddle-rows']
        tiled = ['simd-audit-tiled']
        for mode, candidates in [
            ('--square-layouts', {'tiled': tiled, 'both': roots + tiled}),
            ('--split-blocks', {'split': ['simd-audit-split'], 'split4': ['simd-audit-split-4']}),
        ]:
            with self.subTest(mode=mode), TemporaryDirectory() as tmp:
                args = ['quick.py', mode, '--output', str(Path(tmp) / 'quick.json')]
                with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                        patch.object(quick, 'build') as build, patch.object(quick, 'measure', return_value=[]) as measure, \
                        patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                    quick.main()
                self.assertEqual([call.args[-1] for call in build.call_args_list],
                                 [['simd-audit-portable-loop'], roots, *candidates.values()])
                self.assertEqual(build.call_args.args[-2], [16, 25, 49, 64, 81, 100, 121, 144, 169])
                launches = [call.args[1] for call in measure.call_args_list]
                self.assertEqual(len(launches), 16)
                for i in range(4):
                    self.assertEqual(set(launches[i::4]), {'default', 'roots', *candidates})

    def test_split_arithmetic_uses_intrinsics_and_paired_split4_times(self):
        launches = []
        def measure(binary, name, trial, reference):
            launches.append(name)
            times = {'default': 10, 'loop': 20, 'split4': [10, 20, 40, 80][trial],
                     'arithmetic': [5, 30, 20, 40][trial]}
            for precision in ('f32', 'f64'):
                for direction in ('forward', 'inverse'):
                    yield dict(implementation=name, size=64, precision=precision, direction=direction,
                               trial=trial + 1, monarch_ns=times[name], rustfft_ns=20)

        with TemporaryDirectory() as tmp:
            out = Path(tmp) / 'quick.json'
            args = ['quick.py', '--split-arithmetic', '--sizes', '64', '--output', str(out)]
            with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                    patch.object(quick, 'build') as build, patch.object(quick, 'measure', measure), \
                    redirect_stdout(io.StringIO()) as summary:
                quick.main()
            self.assertEqual([call.args[-1] for call in build.call_args_list],
                             [['simd-audit-interleaved'], ['simd-audit-portable-loop'], ['simd-audit-split-4'],
                              ['simd-audit-split-arithmetic']])
            doc = json.loads(out.read_text())
            for i in range(4):
                self.assertEqual(set(launches[i::4]), set(doc['variants']))
            self.assertIn('arithmetic/split4', summary.getvalue())
            cases = dict(quick.compare(doc['references']['auto'], doc['variants'], 4))
            self.assertEqual(cases[64, 'f32', 'forward'][-1], 0.5)

    def test_native_split_compares_tiles_and_schedule_in_balanced_order(self):
        launches = []

        def measure(binary, name, trial, reference):
            launches.append(name)
            times = {'default': 10, 'overlap': [10, 20, 40, 80][trial],
                     'tiles': [5, 30, 20, 40][trial], 'scheduled': [10, 60, 40, 80][trial]}
            for precision in ('f32', 'f64'):
                for direction in ('forward', 'inverse'):
                    yield dict(implementation=name, size=64, precision=precision, direction=direction,
                               trial=trial + 1, monarch_ns=times[name], rustfft_ns=20)

        with TemporaryDirectory() as tmp:
            out = Path(tmp) / 'quick.json'
            args = ['quick.py', '--native-split', '--sizes', '64', '--output', str(out)]
            with patch('sys.argv', args), patch('platform.machine', return_value='arm64'), \
                    patch.object(quick, 'build') as build, patch.object(quick, 'measure', measure), \
                    redirect_stdout(io.StringIO()) as summary:
                quick.main()
            self.assertEqual([call.args[-1] for call in build.call_args_list],
                             [['simd-audit-interleaved'], ['simd-audit-native-split'], ['simd-audit-tiles'],
                              ['simd-audit-scheduled']])
            doc = json.loads(out.read_text())
            for i in range(4):
                self.assertEqual(set(launches[i::4]), set(doc['variants']))
            self.assertIn('tiles/overlap  scheduled/tiles', summary.getvalue())
            cases = dict(quick.compare(doc['references']['auto'], doc['variants'], 4))
            self.assertEqual(cases[64, 'f32', 'forward'][-2:], [0.5, 2.0])

    def test_rader_inner_isolates_inlining_in_both_layouts(self):
        with TemporaryDirectory() as tmp:
            args = ['quick.py', '--rader-inner', '--output', str(Path(tmp) / 'quick.json')]
            with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                    patch.object(quick, 'build') as build, patch.object(quick, 'measure', return_value=[]), \
                    patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual([call.args[-1] for call in build.call_args_list],
                             [['simd-audit-interleaved'], [],
                              ['simd-audit-interleaved', 'planner-audit-outline'], ['planner-audit-outline']])
            for call in build.call_args_list:
                self.assertTrue({190, 191}.issubset(call.args[-2]))
                self.assertLessEqual(len(call.args[-2]), 20)

    def test_cost_changes_only_the_factor_planner(self):
        for machine, backend in [('arm64', 'native'), ('x86_64', 'native'), ('x86_64', 'sse2')]:
            with self.subTest(machine=machine, backend=backend), TemporaryDirectory() as tmp:
                args = ['quick.py', '--cost', backend, '--output', str(Path(tmp) / 'quick.json')]
                with patch('sys.argv', args), patch('platform.machine', return_value=machine), \
                        patch.object(quick, 'build') as build, patch.object(quick, 'measure', return_value=[]), \
                        patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                    quick.main()
                base = ['simd-audit-sse2'] if backend == 'sse2' else []
                control, candidate = build.call_args_list
                self.assertEqual(control.args[-1], base + ['planner-audit-standard'])
                self.assertEqual(candidate.args[-1], base)
                self.assertEqual(control.args[-2], candidate.args[-2])
                self.assertIn(54, control.args[-2])
                self.assertLessEqual(len(control.args[-2]), 20)

    def test_default_build_has_no_backend_override(self):
        with TemporaryDirectory() as tmp:
            args = ['quick.py', '--sizes', '8,17', '--output', str(Path(tmp) / 'quick.json')]
            with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                    patch.object(quick, 'build') as build, patch.object(quick, 'measure', return_value=[]), \
                    patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual(build.call_count, 1)
            self.assertEqual(build.call_args.args[-2:], ([8, 17], []))
