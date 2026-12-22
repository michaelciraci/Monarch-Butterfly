#!/usr/bin/env python3
"""Small performance checks using cached Cargo builds and paired trials."""
import argparse
import json
import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path
from statistics import geometric_mean, median
from tempfile import TemporaryDirectory

from analyze_families import factors
from sweep import HARNESS, ROOT, build, measure, reusable_trials, sizes_from_spec

POWERS = [1 << bits for bits in range(8, 15)]
POWER_FEATURES = {'default': ['planner-audit-powers'], 'thin8': ['planner-audit-power-thin'],
                  'block4': ['planner-audit-power-block'], 'block8': ['planner-audit-power-eight']}

# Every candidate changes one property of the balanced radix-8 control.
POWER_AUDIT = {name: ['planner-audit-power-' + ('eight' if name == 'default' else name)]
               for name in ('default', 'nozero', 'pressure', 'packed', 'rows16', 'rows32')}

# Small, prime, power of two, four-row, and pressure-sensitive transforms.
SAMPLE = '8,17,22,28,33,56,64,68,88,96,109,116,124,136,153,161,181,187'
# Direct primes, 2p and 3p stages, plus full-vector and unrelated controls.
PRIME_TAIL = '17,37,41,43,61,74,82,97,107,122,123,146,149,167,173,178,179,183,194,96'
RADER_INNER = '96,97,108,109,138,139,180,181,190,191,192,193'
SSE2_COLUMNS = '60,61,70,71,72,73,78,79,88,89,96,97,112,113'

# Keep the same public transforms in every build. Only the internal
# convolution exceeds the public size limit.
TILED_PRIMES = [n for n in range(97, 193) if len(factors(n)) == 1]
BLUESTEIN = '167,173,179'
BLUESTEIN_VARIANTS = {'pad360': 'padded', 'pad384': 'padded-384', 'fused': 'padded-fused'}

# Persistent mixed-radix losses and specialized AVX butterfly candidates.
STRIP_SAMPLE = '18,22,24,28,36,40,42,44,48,54,56,60,62,68,72,76,80,92,96,124'
AVX_STRIP_SAMPLE = '24,36,40,44,48,52,56,60,68,72,80,88,96,104,112,120,136,144,160,192'
MIXED_SAMPLE = '24,27,36,48,54,55,63,72,77,80,81,84,88,96,99,108,112,120,144,192'
AVX_SAMPLE = '12,24,36,48,54,72,80,84,88,96,108,112,120,144,192'
CONVOLUTIONS = {'rader360': 'linear-rader', 'rader384': 'linear-rader-384', 'fused': 'padded-fused'}

# Pair the outer primes with standalone inner lengths. Unrelated controls
# include previously unstable composites and direct prime butterflies.
RADER_DIAG = '88,89,96,97,102,103,108,109,112,113,138,139,143,145,162,163,167,179,192,193'
SSE_DIAG = '9,12,17,18,36,48,54,58,62,72,87,89,107,143,163,167,173,179,192,193'


def diagnostic_variants(backend):
    base = ['simd-audit-' + backend]
    if backend == 'sse2':
        return {'default': base}
    return {'default': base, 'dc': base + ['planner-audit-rader-dc'],
            'outlined': base + ['planner-audit-outline'],
            'both': base + ['planner-audit-rader-dc', 'planner-audit-outline']}


# Compare each experiment to current production on the same backend.
F32_STUDIES = {
    'dc': ('88,89,96,97,102,103,108,109,112,113,162,163,192,193', {'dc': 'rader-dc'}),
    'tails': (PRIME_TAIL, {'scalar': 'scalar-tail', 'overlap': 'prime-tail', 'narrow': 'narrow-tail'}),
    'acc': ('41,53,59,67,83,107,149,167,173,179', {'one': 'acc1', 'two': 'acc2', 'four': 'acc4'}),
    # Newly promoted primes and their inner FFTs. Include the unrelated
    # 145, 152 and 160 regressions as controls alongside 136.
    'rader': ('70,71,78,79,100,101,126,127,130,131,136,137,138,139,145,150,151,152,160', {'typed': 'rader-f32'}),
    'rader-large': ('156,157,162,163,180,181,190,191,192,193,196,197,198,199', {'typed': 'rader-f32'}),
}

SSE2_VARIANTS = {
    'default': ['simd-audit-sse2'],
    'single': ['planner-audit-columns'],
    'outlined': ['simd-audit-sse2', 'planner-audit-outline'],
    'both': ['planner-audit-columns', 'planner-audit-outline'],
}


def f32_study(study, backend, machine):
    sample, experiments = F32_STUDIES[study]
    if study in ('rader', 'rader-large'):
        # Production already uses pre-rounded kernels on AVX. Compare
        # against runtime conversion there. Native x86 can select either
        # SSE2 or AVX depending on compiler flags, so expose both controls.
        converted = {'converted': 'rader-convert'}
        if backend in ('avx', 'fma'):
            experiments = converted
        elif machine == 'x86_64' and backend is None:
            experiments = {**experiments, **converted}
    return sample, experiments


def extra_pairs(variants):
    if 'block8' in variants:
        return [('block8', 'block4'), ('block8', 'thin8')]
    if 'gather' in variants:
        return [('gather', 'radix4'), ('unity', 'gather')]
    if 'tiled' in variants:
        return [('tiled', 'natural'), ('reversed', 'natural'), ('reversed', 'tiled')]
    if 'rader384' in variants:
        return [('rader384', 'rader360'), ('rader384', 'fused')]
    if 'pad384' in variants:
        return [('pad384', 'pad360'), ('fused', 'pad384')]
    if 'both' in variants:
        return [('both', 'dc' if 'dc' in variants else 'single'), ('both', 'outlined')]
    if 'one' in variants:
        return [('two', 'one'), ('four', 'one')]
    if 'narrow' in variants:
        return [('narrow', 'scalar'), ('narrow', 'overlap')]
    return []


def compare(rows, variants, trials):
    times = reusable_trials(rows, variants, trials)
    alternatives = [name for name in variants if name != 'default']
    for n in variants['default']['sizes']:
        for precision in ('f32', 'f64'):
            for direction in ('forward', 'inverse'):
                def samples(name):
                    return [times[name, n, precision, direction, i] for i in range(1, trials + 1)]
                base = samples('default')
                ratios = [median(m / r for m, r in base)]
                for name in alternatives:
                    candidate = samples(name)
                    ratios += [median(m / r for m, r in candidate),
                               median(b[0] / a[0] for a, b in zip(base, candidate))]
                for candidate, control in extra_pairs(variants):
                    ratios.append(median(b[0] / a[0] for a, b in zip(samples(control), samples(candidate))))
                yield (n, precision, direction), ratios


def report(rows, variants, trials):
    cases = list(compare(rows, variants, trials))
    header = 'default/ref'
    for name in variants:
        if name != 'default':
            header += f'  {name}/ref  {name}/default'
    for candidate, control in extra_pairs(variants):
        header += f'  {candidate}/{control}'
    print('length type direction  ' + header)
    for (n, precision, direction), ratios in cases:
        print(f'{n:6} {precision}  {direction:9}', *(f'{x:11.3f}' for x in ratios))
    for precision in ('f32', 'f64'):
        groups = [r for (_, p, _), r in cases if p == precision]
        print(f'{precision} geometric mean  ', *(f'{geometric_mean(c):11.3f}' for c in zip(*groups)))
        print(f'{precision} wins / {len(groups):2}       ', *(f'{sum(x < 1 for x in c):11}' for c in zip(*groups)))


def power_counters(directory, variants, sizes):
    """Optional Linux counters. Store perf's raw CSV including multiplexing coverage."""
    if not shutil.which('perf'):
        return {'unavailable': 'perf not installed'}
    command = ['perf', 'stat', '-x,', '-e', 'cycles:u,instructions:u,cache-references:u,cache-misses:u']
    env = dict(os.environ, LC_ALL='C', FFT_TRIAL='0')
    check = subprocess.run([*command, '--', 'true'], env=env, capture_output=True, text=True)
    if check.returncode or '<not supported>' in check.stderr:
        return {'unavailable': check.stderr.strip()}
    counters = {}
    for name in variants:
        counters[name] = {}
        for n in sizes:
            for precision in ('f32', 'f64'):
                for direction in ('Forward', 'Inverse'):
                    case = f'{n},{precision},{direction}'
                    result = subprocess.run([*command, '--', str(directory / name)],
                                            env=dict(env, FFT_PROFILE=case), capture_output=True, text=True)
                    if result.returncode or result.stdout.strip() != case + ',2048':
                        raise RuntimeError(f'{name} profiling failed for {case}: {result.stderr}')
                    counters[name][case] = result.stderr.strip()
    return counters


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--schedule', choices=('avx', 'fma', 'sse2'),
                      help='compare standalone mixed-radix schedules')
    mode.add_argument('--strip', choices=('avx', 'fma', 'sse2', 'neon'),
                      help='compare the single-vector schedule and cost selector')
    mode.add_argument('--power-audit', action='store_true', help='compare radix-8 storage, schedule, layout and shapes')
    mode.add_argument('--powers', action='store_true', help='compare staged and blocked powers of two, 256 to 16384')
    mode.add_argument('--power-8192', action='store_true', help='compare radix-2 and radix-4 upper stages at 8192')
    mode.add_argument('--extended', action='store_true', help='test unseen lengths 201 through 256')
    mode.add_argument('--future-tiles', choices=('avx', 'fma', 'sse2', 'neon'),
                      help='test grouped spectra on unseen primes above 200')
    mode.add_argument('--tiles', choices=('avx', 'fma', 'sse2', 'neon'),
                      help='compare natural and grouped Bluestein spectra across prime lengths')
    mode.add_argument('--convolution', choices=('avx', 'fma', 'sse2', 'neon'),
                      help='compare zero-padded Rader with fused Bluestein and production')
    mode.add_argument('--bluestein', choices=('avx', 'fma', 'sse2', 'neon'),
                      help='compare production with 360, 384 and fused 384 convolutions')
    mode.add_argument('--diagnose', choices=('avx', 'fma', 'sse2'),
                      help='compare Rader DC and outlining, or RustFFT auto and SSE for SSE2')
    mode.add_argument('--sse2-columns', action='store_true', help='compare SSE2 Rader inner column schedules with and without outlining')
    mode.add_argument('--prime-tail', nargs='?', const='native', choices=('native', 'sse2', 'avx', 'fma', 'neon'),
                      help='compare overlapping f32 prime tails on the same backend (default native)')
    mode.add_argument('--f32-study', choices=F32_STUDIES, help='compare f32 schedules with production')
    parser.add_argument('--backend', choices=('avx', 'fma', 'neon', 'sse2'), help='backend for --f32-study')
    parser.add_argument('--perf', action='store_true', help='collect optional Linux counters after --power-audit')
    parser.add_argument('--accuracy', action='store_true', help='check each variant before timing')
    mode.add_argument('--rader-inner', action='store_true', help='measure Rader and its inner FFTs, comparing outlining on x86-64')
    parser.add_argument('--sizes', help='lengths or ranges, up to 20 lengths')
    parser.add_argument('--trials', type=int, help='default 6 for --power-audit, otherwise 4')
    parser.add_argument('--output', type=Path, default=ROOT / 'target/quick.json')
    args = parser.parse_args()
    if args.trials is None:
        args.trials = 6 if args.power_audit else 4
    if args.perf and not args.power_audit:
        parser.error('--perf requires --power-audit')
    machine = platform.machine()
    sample = RADER_INNER if args.rader_inner else SAMPLE
    experiments = {}
    if args.schedule:
        sample = MIXED_SAMPLE if args.schedule == 'sse2' else AVX_SAMPLE
        alternative = 'short' if args.schedule == 'sse2' else 'rows'
        experiments = {'legacy': 'legacy-schedule', alternative: alternative, 'transpose': 'transpose'}
    if args.strip:
        sample = STRIP_SAMPLE if args.strip in ('sse2', 'neon') else AVX_STRIP_SAMPLE
        experiments = {'strip': 'strip', 'cost': 'cost'}
    if args.extended:
        sample = '201-220'
    if args.future_tiles:
        args.tiles = args.future_tiles
    if args.tiles:
        primes = [n for n in range(201, 241) if len(factors(n)) == 1] if args.future_tiles else TILED_PRIMES
        sample = ','.join(map(str, primes))
        experiments = {name: name for name in ('natural', 'tiled', 'reversed')}
    if args.convolution:
        sample, experiments = BLUESTEIN, CONVOLUTIONS
    if args.bluestein:
        sample, experiments = BLUESTEIN, BLUESTEIN_VARIANTS
    if args.diagnose:
        if machine != 'x86_64':
            parser.error('--diagnose requires x86-64')
        sample = SSE_DIAG if args.diagnose == 'sse2' else RADER_DIAG
    if args.sse2_columns:
        sample = SSE2_COLUMNS
    if args.prime_tail:
        sample = PRIME_TAIL
    if args.backend and not args.f32_study:
        parser.error('--backend requires --f32-study')
    if args.f32_study:
        sample, experiments = f32_study(args.f32_study, args.backend, machine)
        if args.f32_study == 'tails' and args.backend not in ('avx', 'fma'):
            parser.error('narrow tails require --backend avx or fma')
    if args.power_8192:
        if args.sizes:
            parser.error('--power-8192 fixes the length at 8192')
        sizes = [8192]
    elif args.powers or args.power_audit:
        if machine not in ('x86_64', 'arm64', 'aarch64'):
            parser.error('power studies need native x86-64 or ARM64 tiles')
        sizes = sizes_from_spec(args.sizes, limit=16384) if args.sizes else POWERS
        if not set(sizes).issubset(POWERS):
            parser.error('power studies require powers of two from 256 to 16384')
    else:
        sizes = sizes_from_spec(args.sizes or sample, limit=256 if args.extended or args.future_tiles else 200)
    if args.extended and min(sizes) <= 200:
        parser.error('--extended requires sizes above 200')
    if args.tiles and not set(sizes).issubset(primes):
        parser.error('expected a subset of the prime sample ' + sample)
    if len(sizes) > 20 or args.trials < 2:
        parser.error('use at most 20 lengths and at least two trials')
    features = diagnostic_variants(args.diagnose) if args.diagnose else {'default': []}
    if args.sse2_columns:
        if machine != 'x86_64':
            parser.error('--sse2-columns requires x86-64')
        features = SSE2_VARIANTS
    if args.power_8192:
        features = {'default': ['planner-audit-8192'], 'radix4': ['planner-audit-8192-radix4'],
                    'gather': ['planner-audit-8192-gather'], 'unity': ['planner-audit-8192-unity']}
    if args.powers or args.power_audit:
        features = POWER_AUDIT if args.power_audit else POWER_FEATURES
    if args.extended:
        features['default'] = ['planner-audit-extended']
    backend = (args.strip or args.tiles or args.schedule or args.convolution or args.bluestein
               or args.prime_tail or args.backend)
    if backend:
        if backend in ('sse2', 'avx', 'fma'):
            if machine != 'x86_64':
                parser.error(f'{backend} requires x86-64')
            features['default'] = ['simd-audit-' + backend]
        elif backend == 'neon' and machine not in ('aarch64', 'arm64'):
            parser.error('neon requires AArch64')
    if args.future_tiles:
        features['default'].append('planner-audit-extended')
    for name, feature in experiments.items():
        features[name] = [*features['default'], 'planner-audit-' + feature]
    if args.prime_tail:
        features['overlap'] = [*features['default'], 'planner-audit-prime-tail']
    if args.rader_inner and machine == 'x86_64':
        features['outlined'] = ['planner-audit-outline']
    variants = {k: dict(sizes=sizes, features=v) for k, v in features.items()}
    result = dict(machine=machine, trials=args.trials, variants=variants, references={})
    with TemporaryDirectory() as tmp:
        for name, flags in features.items():
            if args.accuracy:
                cmd = ['cargo', 'test', '--release', '--lib', '--test', 'accuracy']
                if flags:
                    cmd.extend(['--features', ','.join(flags)])
                env = dict(os.environ, FFT_SIZES=','.join(map(str, sizes)))
                if args.powers or args.power_audit:
                    env.setdefault('RUST_MIN_STACK', '16777216')
                subprocess.run(cmd, cwd=ROOT, env=env, check=True)
            build(HARNESS, ROOT / 'target/quick', Path(tmp) / name, sizes, flags)
        references = ['sse'] if 'simd-audit-sse2' in features['default'] else ['auto']
        if args.diagnose == 'sse2':
            references = ['auto', 'sse']
        rows = {ref: [] for ref in references}
        for trial in range(args.trials):
            order = list(variants)
            if len(order) == 3:
                # Three trials per cycle give each plan each position.
                i = trial % 3
                order = order[i:] + order[:i]
                if trial % 6 >= 3:
                    order.reverse()
            elif len(order) == 6:
                # Each plan follows every other plan once per six trials.
                order = [order[(trial + offset) % 6] for offset in (0, 1, 5, 2, 4, 3)]
            elif len(order) == 4:
                # Balance positions and immediate predecessors over four trials.
                order = [order[(trial + offset) % 4] for offset in (0, 1, 3, 2)]
            elif trial % 2:
                order.reverse()
            for ref in (references[::-1] if trial % 2 else references):
                for name in order:
                    binary = Path(tmp) / name
                    rows[ref].extend(measure(binary, name, trial, ref))
        for ref, samples in rows.items():
            label = 'SSE4.1' if ref == 'sse' else ref
            print(f'{machine}  Monarch vs RustFFT {label}')
            report(samples, variants, args.trials)
            result['references'][ref] = samples
        if args.perf:
            result['perf'] = power_counters(Path(tmp), variants, sizes)
            if 'unavailable' in result['perf']:
                print('Skipping hardware counters.', result['perf']['unavailable'], file=sys.stderr)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
