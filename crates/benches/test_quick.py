import io
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import quick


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

    def test_default_build_has_no_backend_override(self):
        with TemporaryDirectory() as tmp:
            args = ['quick.py', '--sizes', '8,17', '--output', str(Path(tmp) / 'quick.json')]
            with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                    patch.object(quick, 'build') as build, patch.dict('os.environ', RUSTFLAGS='flags'), patch.object(quick, 'measure', return_value=[]), \
                    patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual(build.call_count, 1)
            self.assertEqual(build.call_args.args[-2:], ([8, 17], 'flags'))
