import io
from collections import Counter
import json
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import quick
import power_asm
import plan_asm
from analyze_families import planner


class FocusedBenchmarks(unittest.TestCase):
    def test_power_counter_fallback_and_grid(self):
        with patch.object(quick.shutil, 'which', return_value=None):
            self.assertIn('unavailable', quick.power_counters(Path('.'), ['nozero'], [8192]))

        def launch(cmd, env, **kwargs):
            case = env.get('FFT_PROFILE')
            return quick.subprocess.CompletedProcess(cmd, 0, case + ',2048' if case else '', '123,,cycles:u')

        with patch.object(quick.shutil, 'which', return_value='perf'), \
                patch.object(quick.subprocess, 'run', side_effect=launch):
            samples = quick.power_counters(Path('.'), ['nozero'], [8192])
            self.assertEqual(len(samples['nozero']), 4)
            self.assertEqual(samples['nozero']['8192,f64,Inverse'], '123,,cycles:u')

    def test_power_spills(self):
        remarks = """note: stack-frame-layout (analysis):
      Function: probe_forward
      Offset: [SP-8], Type: Spill, Align: 16, Size: 8
      Offset: [SP-72], Type: Variable, Align: 8, Size: 64
      Offset: [SP-104], Type: Spill, Align: 32, Size: 32
note: stack-frame-layout (analysis):
      Function: _probe_inverse
      Offset: [SP-8], Type: Variable, Align: 8, Size: 8
"""
        self.assertEqual(plan_asm.spill_slots(remarks), {'probe_forward': 40, 'probe_inverse': 0})
        self.assertEqual(power_asm.counts('vfmaddsub231pd %ymm2, %ymm1, %ymm0')['alternating_fma'], 1)

    def test_power_memory_sites(self):
        stats = power_asm.counts("leaq 8(%rsp), %rax\nvmovups (%rax), %ymm0\n"
                                 "ldr q0, [sp, #16]\nbl memcpy\nstr q0, [x1]")
        self.assertEqual(stats['memory_sites'], 3)
        self.assertEqual(stats['memcpy'], 1)
        self.assertEqual(stats['memset'], 0)

    def test_blocked_powers(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / 'quick.json'
            args = ['quick.py', '--powers', '--output', str(out)]
            with patch('sys.argv', args), patch.object(quick, 'build') as build, \
                    patch.object(quick, 'measure', return_value=[]) as measure, patch.object(quick, 'report'), \
                    patch.object(quick.platform, 'machine', return_value='arm64'), redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual([c.args[-2:] for c in build.call_args_list],
                             [([256, 512, 1024, 2048, 4096, 8192, 16384], ['planner-audit-power-' + f for f in features])
                              for features in (['eight'], ['thin'], ['nozero'], ['thin', 'nozero'])])
            self.assertEqual(quick.extra_pairs(json.loads(out.read_text())['variants']), [('thin8-nozero', 'thin8')])
            names = [c.args[1] for c in measure.call_args_list]
            launches = [names[i:i + 4] for i in range(0, 16, 4)]
            for position in zip(*launches):
                self.assertCountEqual(position, quick.POWER_FEATURES)
            pairs = Counter(pair for row in launches for pair in zip(row, row[1:]))
            self.assertEqual((len(pairs), set(pairs.values())), (12, {1}))
            with patch('sys.argv', args + ['--sizes', '256,300']), redirect_stderr(io.StringIO()), \
                    self.assertRaises(SystemExit):
                quick.main()

    def test_sizes_stay_in_the_tuned_range(self):
        with self.assertRaises(ValueError):
            quick.sizes_from_spec('201')
        with self.assertRaises(ValueError):
            quick.sizes_from_spec('257', limit=256)

    def test_compare_takes_medians_of_paired_ratios(self):
        times = {'default': [100, 1000, 200], 'thin8': [105, 100, 240]}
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
                expected = 'interleaved-rader-product' if backend == 'SSE2' else 'interleaved-rader'
                self.assertEqual(planner(n, 'f64', True, backend), expected)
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
