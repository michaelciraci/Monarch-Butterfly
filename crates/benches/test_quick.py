import io
import json
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import quick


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

    def test_rader_pairs_only_the_two_prime_lengths_by_default(self):
        with TemporaryDirectory() as tmp:
            args = ['quick.py', '--rader', '--output', str(Path(tmp) / 'quick.json')]
            with patch('sys.argv', args), patch.object(quick, 'build') as build, \
                    patch.object(quick, 'measure', return_value=[]), patch.object(quick, 'report'), \
                    redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual([call.args[-2:] for call in build.call_args_list],
                             [([109, 181], ['planner-audit-prime-control']),
                              ([109, 181], ['planner-audit-rader'])])

    def test_default_build_has_no_backend_override(self):
        with TemporaryDirectory() as tmp:
            args = ['quick.py', '--sizes', '8,17', '--output', str(Path(tmp) / 'quick.json')]
            with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                    patch.object(quick, 'build') as build, patch.object(quick, 'measure', return_value=[]), \
                    patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual(build.call_count, 1)
            self.assertEqual(build.call_args.args[-2:], ([8, 17], []))
