import io
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import quick
from analyze_families import planner


class FocusedBenchmarks(unittest.TestCase):
    def test_sizes_stay_in_the_tuned_range(self):
        with self.assertRaises(ValueError):
            quick.sizes_from_spec('201')
        with self.assertRaises(ValueError):
            quick.sizes_from_spec('257', limit=256)

    def test_compare_takes_medians_of_paired_ratios(self):
        times = {'default': [100, 1000, 200], 'candidate': [105, 100, 240]}
        rows = [dict(implementation=name, size=256, precision=p, direction=d, trial=i,
                     monarch_ns=ns, rustfft_ns=100)
                for name, samples in times.items() for p in ('f32', 'f64') for d in ('forward', 'inverse')
                for i, ns in enumerate(samples, 1)]
        variants = {name: dict(sizes=[256]) for name in times}
        cases = dict(quick.compare(rows[::-1], variants, 3))
        self.assertEqual(len(cases), 4)
        # Median of 1.05, 0.1 and 1.2. Dividing the two medians would yield 0.525.
        self.assertEqual(cases[256, 'f64', 'forward'], [2, 1.05, 1.05])
        with self.assertRaisesRegex(ValueError, 'missing'):
            list(quick.compare(rows[:-1], variants, 3))

    def test_promoted_families(self):
        for p in ('f32', 'f64'):
            self.assertEqual(planner(6, p, True), 'direct-row')
            for n in (125, 175):
                self.assertEqual(planner(n, p, True), 'interleaved-mixed')
        for backend in ('SSE2', 'AVX', 'AVX+FMA'):
            self.assertEqual(planner(5, 'f32', True, backend), 'direct-row')
            for n in (5, 7):
                self.assertEqual(planner(n, 'f64', True, backend, 'forward'), 'odd-butterfly')
                self.assertEqual(planner(n, 'f64', True, backend, 'inverse'), 'direct-row')
            for n in (131, 151):
                expected = {'SSE2': 'interleaved-rader-product', 'AVX': 'interleaved-rader'}
                if n == 151:
                    expected['AVX+FMA'] = 'interleaved-rader'
                self.assertEqual(planner(n, 'f64', True, backend), expected.get(backend, 'compact-prime'))
        self.assertEqual(planner(7, 'f64', True, 'NEON — Linux ARM', 'forward'), 'direct-row')
        self.assertEqual(planner(5, 'f32', True, 'NEON'), 'odd-butterfly')

    def test_standalone_inverse_pairs(self):
        x86 = {(3, 'f64'), (9, 'f32'), (9, 'f64'), (11, 'f32'), (11, 'f64'), (13, 'f32')}
        arm = {(3, 'f32'), (5, 'f32'), (7, 'f32'), (9, 'f32'), (9, 'f64')}
        for backend in ('SSE2', 'AVX', 'AVX+FMA', 'NEON — Apple Silicon', 'NEON — Linux ARM'):
            expected = arm if backend.startswith('NEON') else x86
            for direction, selected in [('forward', set()), ('inverse', expected), (None, expected)]:
                actual = {(n, p) for n in range(1, 201) for p in ('f32', 'f64')
                          if 'swapped-pairs' in planner(n, p, True, backend, direction)}
                self.assertEqual(actual, selected)

    def test_planner_families(self):
        for n in (136, 152, 184):
            self.assertEqual(planner(n, 'f32', True), 'interleaved-mixed')
        for n in (61, 73, 109, 137, 181, 199):
            self.assertEqual(planner(n, 'f64', True), 'interleaved-rader')
            self.assertNotEqual(planner(n, 'f64', False), 'interleaved-rader')
        self.assertEqual(planner(17, 'f64', True), 'odd-butterfly')
        self.assertEqual(planner(107, 'f64', False), 'odd-butterfly')
        for n in (37, 67, 107):
            for backend in ('SSE2', 'AVX', 'AVX+FMA', 'NEON — Apple Silicon'):
                self.assertEqual(planner(n, 'f64', True, backend), 'compact-prime')
        self.assertEqual(planner(163, 'f32', True, 'AVX+FMA'), 'compact-prime')
        for precision, backend, expected in (
                ('f32', 'SSE2', 'padded-rader'), ('f64', 'SSE2', 'compact-prime'),
                ('f32', 'AVX', 'padded-rader'), ('f64', 'AVX', 'padded-rader'),
                ('f32', 'AVX+FMA', 'compact-prime'), ('f64', 'AVX+FMA', 'compact-prime')):
            self.assertEqual(planner(179, precision, True, backend), expected)
        self.assertEqual(planner(193, 'f32', True, 'AVX+FMA'), 'interleaved-rader')

    def test_default_build_has_no_backend_override(self):
        with TemporaryDirectory() as tmp:
            args = ['quick.py', '--sizes', '8,17', '--output', str(Path(tmp) / 'quick.json')]
            with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                    patch.object(quick, 'build') as build, patch.dict('os.environ', RUSTFLAGS='flags'), patch.object(quick, 'measure', return_value=[]), \
                    patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual(build.call_count, 1)
            self.assertEqual(build.call_args.args[-2:], ([8, 17], 'flags'))
