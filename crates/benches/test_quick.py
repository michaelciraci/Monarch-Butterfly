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
    def test_schedule_and_convolution_builds(self):
        for mode, backends, sizes, overrides in [
            ('schedule', ['sse2'], quick.MIXED_SAMPLE, ['legacy-schedule', 'short', 'transpose']),
            ('schedule', ['avx', 'fma'], '12,24,36,48,54,72,80,84,88,96,108,112,120,144,192',
             ['legacy-schedule', 'rows', 'transpose']),
            ('strip', ['avx', 'fma'], quick.AVX_STRIP_SAMPLE, ['strip', 'cost']),
            ('strip', ['sse2', 'neon'], quick.STRIP_SAMPLE, ['strip', 'cost']),
            ('tiles', ['avx', 'fma', 'sse2', 'neon'], ','.join(map(str, quick.TILED_PRIMES)),
             ['natural', 'tiled', 'reversed']),
            ('convolution', ['avx', 'fma', 'sse2', 'neon'], '167,173,179',
             ['linear-rader', 'linear-rader-384', 'padded-fused']),
        ]:
            for backend in backends:
                with self.subTest(mode=mode, backend=backend), TemporaryDirectory() as tmp:
                    machine = 'arm64' if backend == 'neon' else 'x86_64'
                    out = Path(tmp) / 'quick.json'
                    args = ['quick.py', '--' + mode, backend, '--trials', '8', '--output', str(out)]
                    with patch('sys.argv', args), patch('platform.machine', return_value=machine), \
                            patch.object(quick, 'build') as build, patch.object(quick, 'measure', return_value=[]), \
                            patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                        quick.main()
                    refs = json.loads(out.read_text())['references']
                    self.assertEqual(list(refs), ['sse' if backend == 'sse2' else 'auto'])
                    base = [] if backend == 'neon' else ['simd-audit-' + backend]
                    expected = [base] + [base + ['planner-audit-' + f] for f in overrides]
                    self.assertEqual([c.args[-2:] for c in build.call_args_list],
                                     [(quick.sizes_from_spec(sizes), flags) for flags in expected])
                    if mode == 'convolution':
                        variants = json.loads(out.read_text())['variants']
                        self.assertEqual(quick.extra_pairs(variants),
                                         [('rader384', 'rader360'), ('rader384', 'fused')])

    def test_power_experiment(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / 'quick.json'
            args = ['quick.py', '--power-8192', '--output', str(out)]
            with patch('sys.argv', args), patch.object(quick, 'build') as build, \
                    patch.object(quick, 'measure', return_value=[]), patch.object(quick, 'report'), \
                    redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual([c.args[-2:] for c in build.call_args_list],
                             [([8192], ['planner-audit-8192' + suffix]) for suffix in ('', '-radix4', '-gather', '-unity')])
            self.assertEqual(list(json.loads(out.read_text())['references']), ['auto'])

    def test_power_audit_balances_positions_and_predecessors(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / 'audit.json'
            args = ['quick.py', '--power-audit', '--sizes', '256,8192', '--output', str(out)]
            with patch('sys.argv', args), patch.object(quick, 'build') as build, \
                    patch.object(quick, 'measure', return_value=[]) as measure, patch.object(quick, 'report'), \
                    patch.object(quick.platform, 'machine', return_value='x86_64'), redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual([c.args[-2:] for c in build.call_args_list],
                             [([256, 8192], ['planner-audit-power-' + f])
                              for f in ('eight', 'nozero', 'pressure', 'packed', 'rows16', 'rows32')])
            names = [c.args[1] for c in measure.call_args_list]
            self.assertEqual(len(names), 36)
            launches = [names[i:i + 6] for i in range(0, 36, 6)]
            for position in zip(*launches):
                self.assertEqual(set(position), set(quick.POWER_AUDIT))
            pairs = Counter(pair for row in launches for pair in zip(row, row[1:]))
            self.assertEqual(len(pairs), 30)
            self.assertEqual(set(pairs.values()), {1})

    def test_power_counter_fallback_and_grid(self):
        with patch.object(quick.shutil, 'which', return_value=None):
            self.assertIn('unavailable', quick.power_counters(Path('.'), ['packed'], [8192]))

        def launch(cmd, env, **kwargs):
            case = env.get('FFT_PROFILE')
            return quick.subprocess.CompletedProcess(cmd, 0, case + ',2048' if case else '', '123,,cycles:u')

        with patch.object(quick.shutil, 'which', return_value='perf'), \
                patch.object(quick.subprocess, 'run', side_effect=launch):
            samples = quick.power_counters(Path('.'), ['packed'], [8192])
            self.assertEqual(len(samples['packed']), 4)
            self.assertEqual(samples['packed']['8192,f64,Inverse'], '123,,cycles:u')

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
                    patch.object(quick, 'measure', return_value=[]), patch.object(quick, 'report'), \
                    patch.object(quick.platform, 'machine', return_value='arm64'), redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual([c.args[-2:] for c in build.call_args_list],
                             [([256, 512, 1024, 2048, 4096, 8192, 16384], ['planner-audit-' + feature])
                              for feature in ('powers', 'power-thin', 'power-block', 'power-eight')])
            self.assertEqual(quick.extra_pairs(json.loads(out.read_text())['variants']),
                             [('block8', 'block4'), ('block8', 'thin8')])
            with patch('sys.argv', args + ['--sizes', '256,300']), redirect_stderr(io.StringIO()), \
                    self.assertRaises(SystemExit):
                quick.main()

    def test_extended_sizes_are_opt_in(self):
        with self.assertRaises(ValueError):
            quick.sizes_from_spec('201')
        with self.assertRaises(ValueError):
            quick.sizes_from_spec('257', limit=256)
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / 'quick.json'
            args = ['quick.py', '--extended', '--sizes', '241-256', '--output', str(out)]
            with patch('sys.argv', args), patch.object(quick, 'build') as build, \
                    patch.object(quick, 'measure', return_value=[]), patch.object(quick, 'report'), \
                    redirect_stdout(io.StringIO()):
                quick.main()
            self.assertEqual(build.call_args.args[-2:], (list(range(241, 257)), ['planner-audit-extended']))

    def test_extrapolation_keeps_the_same_backend(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / 'quick.json'
            args = ['quick.py', '--future-tiles', 'avx', '--output', str(out)]
            with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                    patch.object(quick, 'build'), patch.object(quick, 'measure', return_value=[]), \
                    patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                quick.main()
            variants = json.loads(out.read_text())['variants']
            self.assertEqual(set(variants), {'default', 'natural', 'tiled', 'reversed'})
            for v in variants.values():
                self.assertEqual(v['sizes'], [211, 223, 227, 229, 233, 239])
                self.assertEqual(v['features'][:2], ['simd-audit-avx', 'planner-audit-extended'])

    def test_bluestein_variants_share_backend_and_sizes(self):
        for backend in ('avx', 'fma', 'sse2', 'neon'):
            with self.subTest(backend=backend), TemporaryDirectory() as tmp:
                machine = 'arm64' if backend == 'neon' else 'x86_64'
                out = Path(tmp) / 'quick.json'
                args = ['quick.py', '--bluestein', backend, '--accuracy', '--trials', '8', '--output', str(out)]
                with patch('sys.argv', args), patch('platform.machine', return_value=machine), \
                        patch.object(quick.subprocess, 'run') as check, patch.object(quick, 'build') as build, \
                        patch.object(quick, 'measure', return_value=[]) as run, patch.object(quick, 'report'), \
                        redirect_stdout(io.StringIO()):
                    quick.main()
                base = [] if backend == 'neon' else ['simd-audit-' + backend]
                expected = [base] + [base + ['planner-audit-' + name]
                                     for name in ('padded', 'padded-384', 'padded-fused')]
                self.assertEqual([c.args[-2:] for c in build.call_args_list],
                                 [([167, 173, 179], flags) for flags in expected])
                self.assertEqual([c.kwargs['env']['FFT_SIZES'] for c in check.call_args_list], ['167,173,179'] * 4)
                variants = json.loads(out.read_text())['variants']
                self.assertEqual(quick.extra_pairs(variants), [('pad384', 'pad360'), ('fused', 'pad384')])
                names = [c.args[1] for c in run.call_args_list]
                for i in range(4):
                    self.assertCountEqual(names[i::4], list(variants) * 2)

    def test_diagnostics_pair_rader_variants_and_reference_planners(self):
        for backend in ('avx', 'fma', 'sse2'):
            with self.subTest(backend=backend), TemporaryDirectory() as tmp:
                out = Path(tmp) / 'quick.json'
                args = ['quick.py', '--diagnose', backend, '--output', str(out)]
                with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                        patch.object(quick, 'build') as build, patch.object(quick, 'measure', return_value=[]) as run, \
                        patch.object(quick, 'report'), redirect_stdout(io.StringIO()):
                    quick.main()
                doc = json.loads(out.read_text())
                variants = doc['variants']
                sizes = variants['default']['sizes']
                self.assertLessEqual(len(sizes), 20)
                base = ['simd-audit-' + backend]
                self.assertEqual(variants['default']['features'], base)
                if backend == 'sse2':
                    self.assertEqual(build.call_count, 1)
                    self.assertEqual(list(doc['references']), ['auto', 'sse'])
                    self.assertEqual([c.args[-1] for c in run.call_args_list], ['auto', 'sse', 'sse', 'auto'] * 2)
                else:
                    self.assertTrue({88, 89, 138, 139, 143, 162, 163, 192, 193}.issubset(sizes))
                    self.assertEqual(list(doc['references']), ['auto'])
                    dc, outline = 'planner-audit-rader-dc', 'planner-audit-outline'
                    self.assertEqual([c.args[-1] for c in build.call_args_list],
                                     [base, base + [dc], base + [outline], base + [dc, outline]])
                    self.assertEqual(quick.extra_pairs(variants), [('both', 'dc'), ('both', 'outlined')])
                    for i in range(4):
                        self.assertCountEqual([c.args[1] for c in run.call_args_list[i::4]], list(variants))

    def test_rader_studies_cover_new_avx_primes_with_controls(self):
        original = {61, 73, 89, 97, 103, 109, 113}
        candidates = []
        for study in ('rader', 'rader-large'):
            sizes = quick.sizes_from_spec(quick.F32_STUDIES[study][0])
            primes = [n for n in sizes if planner(n, 'f32', True, 'AVX') == 'interleaved-rader']
            controls = [145, 152, 160] if study == 'rader' else []
            self.assertCountEqual(sizes, primes + [p - 1 for p in primes] + controls)
            self.assertLessEqual(len(sizes), 20)
            candidates.extend(primes)
        for backend in ('AVX', 'AVX+FMA'):
            expected = [n for n in range(1, 201) if n not in original
                        and planner(n, 'f32', True, backend) == 'interleaved-rader']
            self.assertCountEqual(candidates, expected)

    def test_rader_controls_follow_backend(self):
        for study in ('rader', 'rader-large'):
            typed = {'typed': 'rader-f32'}
            converted = {'converted': 'rader-convert'}
            for backend in ('avx', 'fma'):
                self.assertEqual(quick.f32_study(study, backend, 'x86_64')[1], converted)
            self.assertEqual(quick.f32_study(study, 'sse2', 'x86_64')[1], typed)
            self.assertEqual(quick.f32_study(study, 'neon', 'arm64')[1], typed)
            self.assertEqual(quick.f32_study(study, None, 'x86_64')[1], {**typed, **converted})

    def test_f32_studies_check_and_time_matching_variants(self):
        for study, flags in [('tails', ['scalar-tail', 'prime-tail', 'narrow-tail']),
                             ('acc', ['acc1', 'acc2', 'acc4']), ('rader', ['rader-convert']),
                             ('rader-large', ['rader-convert'])]:
            with self.subTest(study=study), TemporaryDirectory() as tmp:
                args = ['quick.py', '--f32-study', study, '--backend', 'fma', '--accuracy',
                        '--trials', '8', '--output', str(Path(tmp) / 'quick.json')]
                with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                        patch.object(quick.subprocess, 'run') as check, patch.object(quick, 'build') as build, \
                        patch.object(quick, 'measure', return_value=[]) as measure, patch.object(quick, 'report'), \
                        redirect_stdout(io.StringIO()):
                    quick.main()
                base = ['simd-audit-fma']
                expected = [base] + [base + ['planner-audit-' + f] for f in flags]
                self.assertEqual([c.args[-1] for c in build.call_args_list], expected)
                self.assertEqual([c.args[0][-1] for c in check.call_args_list], [','.join(v) for v in expected])
                for test, bench in zip(check.call_args_list, build.call_args_list):
                    self.assertEqual(test.kwargs['env']['FFT_SIZES'], ','.join(map(str, bench.args[-2])))
                order = [c.args[1] for c in measure.call_args_list]
                self.assertEqual(len(order), 8 * len(expected))
                for i in range(len(expected)):
                    self.assertCountEqual(order[i::len(expected)], list(dict.fromkeys(order)) * (8 // len(expected)))

    def test_prime_tail_keeps_backend_and_alternates(self):
        def measure(binary, name, trial, reference):
            for precision in ('f32', 'f64'):
                for direction in ('forward', 'inverse'):
                    yield dict(implementation=name, size=167, precision=precision, direction=direction,
                               trial=trial + 1, monarch_ns=90, rustfft_ns=100)

        for backend, machine in [('fma', 'x86_64'), ('avx', 'x86_64'), ('sse2', 'x86_64'),
                                 ('neon', 'aarch64'), (None, 'arm64')]:
            with self.subTest(backend=backend), TemporaryDirectory() as tmp:
                args = ['quick.py', '--prime-tail']
                if backend:
                    args.append(backend)
                args.extend(['--sizes', '167', '--trials', '8', '--output', str(Path(tmp) / 'quick.json')])
                with patch('sys.argv', args), patch('platform.machine', return_value=machine), \
                        patch.object(quick, 'build') as build, patch.object(quick, 'measure', side_effect=measure) as run, \
                        redirect_stdout(io.StringIO()):
                    quick.main()
                base = ['simd-audit-' + backend] if machine == 'x86_64' else []
                self.assertEqual([call.args[-1] for call in build.call_args_list],
                                 [base, [*base, 'planner-audit-prime-tail']])
                self.assertEqual([call.args[1] for call in run.call_args_list],
                                 ['default', 'overlap', 'overlap', 'default'] * 4)

    def test_rader_inner_pairs_by_trial_and_alternates_order(self):
        launches = []

        def measure(binary, name, trial, reference):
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
        times = {'default': [100] * 4, 'single': [100, 200, 400, 800],
                 'outlined': [50] * 4, 'both': [100, 100, 200, 800]}

        def measure(binary, name, trial, reference):
            for n in (112, 113):
                for precision in ('f32', 'f64'):
                    for direction in ('forward', 'inverse'):
                        yield dict(implementation=name, size=n, precision=precision, direction=direction,
                                   trial=trial + 1, monarch_ns=times[name][trial], rustfft_ns=100)

        with TemporaryDirectory() as tmp:
            out = Path(tmp) / 'quick.json'
            args = ['quick.py', '--sse2-columns', '--sizes', '112,113', '--output', str(out)]
            with patch('sys.argv', args), patch('platform.machine', return_value='x86_64'), \
                    patch.object(quick, 'build') as build, patch.object(quick, 'measure', side_effect=measure) as run, \
                    redirect_stdout(io.StringIO()) as output:
                quick.main()
            self.assertEqual([call.args[-2:] for call in build.call_args_list], [
                ([112, 113], ['simd-audit-sse2']), ([112, 113], ['planner-audit-columns']),
                ([112, 113], ['simd-audit-sse2', 'planner-audit-outline']),
                ([112, 113], ['planner-audit-columns', 'planner-audit-outline'])])
            launches = [call.args[1] for call in run.call_args_list]
            self.assertEqual(len(launches), 16)
            for position in range(4):
                self.assertCountEqual(launches[position::4], list(times))
            doc = json.loads(out.read_text())
            self.assertEqual(list(doc['variants']), list(times))
            self.assertIn('both/single  both/outlined', output.getvalue())
            cases = dict(quick.compare(doc['references']['sse'][::-1], doc['variants'], 4))
            self.assertEqual(cases[113, 'f64', 'forward'], [1, 3, 3, .5, .5, 1.5, 1.5, .75, 3])

    def test_sse2_sample_pairs_each_rader_prime_with_its_inner_fft(self):
        sizes = quick.sizes_from_spec(quick.SSE2_COLUMNS)
        self.assertEqual(sizes[1::2], [61, 71, 73, 79, 89, 97, 113])
        self.assertEqual(sizes[::2], [n - 1 for n in sizes[1::2]])
        for n in sizes[1::2]:
            self.assertEqual(planner(n, 'f64', True), 'interleaved-rader')
            self.assertEqual(planner(n - 1, 'f64', True), 'interleaved-mixed')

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
