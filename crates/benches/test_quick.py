import io
import json
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import quick
from analyze_families import planner


class FocusedBenchmarks(unittest.TestCase):
    def test_rader_inner_pairs_by_trial_and_alternates_order(self):
        launches = []

        def measure(binary, name, trial):
            launches.append((trial, name))
            for precision in ('f32', 'f64'):
                for direction in ('forward', 'inverse'):
                    times = [105, 100, 240] if name == 'outlined' else [100, 1000, 200]
                    yield dict(implementation=name, size=191, precision=precision, direction=direction,
                               trial=trial + 1, monarch_ns=times[trial],
                               rustfft_ns=100)

        with TemporaryDirectory() as tmp:
            out = Path(tmp) / 'quick.json'
            args = ['quick.py', '--rader-inner', '--sizes', '191', '--trials', '3', '--output', str(out)]
            with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                    patch.object(quick, 'build') as build, patch.object(quick, 'measure', measure), \
                    redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual(build.call_count, 2)
            doc = json.loads(out.read_text())
            self.assertEqual(doc['variants']['default']['features'], [])
            self.assertEqual(doc['variants']['outlined']['features'], ['planner-audit-outline'])
            self.assertEqual(launches[2:4], [(1, 'outlined'), (1, 'default')])
            rows = doc['references']['auto']
            cases = dict(quick.compare(rows[::-1], doc['variants'], 3))
            self.assertEqual(len(cases), 4)
            self.assertEqual(cases[191, 'f64', 'forward'], [2, 1.05, 1.05])
            with self.assertRaisesRegex(ValueError, 'missing'):
                list(quick.compare(rows[:-1], doc['variants'], 3))

    def test_sse2_columns_pairs_the_same_backend(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / 'quick.json'
            args = ['quick.py', '--sse2-columns', '--sizes', '60,61', '--output', str(out)]
            with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                    patch.object(quick, 'build') as build, patch.object(quick, 'measure', return_value=[]) as measure, \
                    patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual([call.args[-2:] for call in build.call_args_list], [
                ([60, 61], ['simd-audit-sse2']), ([60, 61], ['planner-audit-columns'])])
            self.assertEqual([call.args[1] for call in measure.call_args_list],
                             ['default', 'single', 'single', 'default'] * 2)
            self.assertEqual(list(json.loads(out.read_text())['variants']), ['default', 'single'])

    def test_sse2_columns_rejects_arm_and_conflicting_modes(self):
        for extra in ([], ['--rader-inner']):
            with patch('sys.argv', ['quick.py', '--sse2-columns', *extra]), \
                    patch('platform.machine', return_value='arm64' if not extra else 'x86_64'), \
                    redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                quick.main()

    def test_rader_inner_uses_production_build_on_arm(self):
        for machine in ('arm64', 'aarch64'):
            with self.subTest(machine=machine), TemporaryDirectory() as tmp:
                out = Path(tmp) / 'quick.json'
                args = ['quick.py', '--rader-inner', '--output', str(out)]
                with patch('sys.argv', args), patch('platform.machine', return_value=machine), \
                        patch.object(quick, 'build') as build, patch.object(quick, 'measure', return_value=[]), \
                        patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                    quick.main()
                self.assertEqual(build.call_count, 1)
                self.assertEqual(build.call_args.args[-2:], (quick.sizes_from_spec(quick.RADER_INNER), []))
                self.assertEqual(list(json.loads(out.read_text())['variants']), ['default'])

    def test_planner_families(self):
        for n in (136, 152, 184):
            self.assertEqual(planner(n, 'f32', True), 'interleaved-mixed')
        for n in (61, 73, 109, 137, 181, 199):
            self.assertEqual(planner(n, 'f64', True), 'interleaved-rader')
            self.assertNotEqual(planner(n, 'f64', False), 'interleaved-rader')
        for n in (17, 67, 107):
            self.assertEqual(planner(n, 'f64', True), 'odd-butterfly')

    def test_default_build_has_no_backend_override(self):
        with TemporaryDirectory() as tmp:
            args = ['quick.py', '--sizes', '8,17', '--output', str(Path(tmp) / 'quick.json')]
            with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                    patch.object(quick, 'build') as build, patch.object(quick, 'measure', return_value=[]), \
                    patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual(build.call_count, 1)
            self.assertEqual(build.call_args.args[-2:], ([8, 17], []))
