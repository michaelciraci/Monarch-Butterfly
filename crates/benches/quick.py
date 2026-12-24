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
POWER_FEATURES = {'default': ['planner-audit-power-eight'], 'thin8': ['planner-audit-power-thin'],
                  'nozero': ['planner-audit-power-nozero'],
                  'thin8-nozero': ['planner-audit-power-thin', 'planner-audit-power-nozero']}

# Small, prime, power of two, four-row, and pressure-sensitive transforms.
SAMPLE = '8,17,22,28,33,56,64,68,88,96,109,116,124,136,153,161,181,187'
# Direct primes, 2p and 3p stages, plus full-vector and unrelated controls.
PRIME_TAIL = '17,37,41,43,61,74,82,97,107,122,123,146,149,167,173,178,179,183,194,96'
RADER_INNER = '96,97,108,109,138,139,180,181,190,191,192,193'

# Keep the same public transforms in every build. Only the internal
# convolution exceeds the public size limit.
TILED_PRIMES = [n for n in range(97, 193) if len(factors(n)) == 1]
BLUESTEIN = '167,173,179'
BLUESTEIN_VARIANTS = {'pad360': 'padded', 'pad384': 'padded-384', 'fused': 'padded-fused'}
CONVOLUTIONS = {'rader360': 'linear-rader', 'rader384': 'linear-rader-384', 'fused': 'padded-fused'}

# Pair the outer primes with standalone inner lengths. Unrelated controls
# include previously unstable composites and direct prime butterflies.
RADER_DIAG = '88,89,96,97,102,103,108,109,112,113,138,139,143,145,162,163,167,179,192,193'


def outline_variants(backend):
    base = ['simd-audit-' + backend]
    return {'default': base, 'outlined': base + ['planner-audit-outline']}


# Compare each experiment to current production on the same backend.
F32_STUDIES = {
    # Newly promoted primes and their inner FFTs. Include the unrelated
    # 145, 152 and 160 regressions as controls alongside 136.
    'rader': ('70,71,78,79,100,101,126,127,130,131,136,137,138,139,145,150,151,152,160', {'typed': 'rader-f32'}),
    'rader-large': ('156,157,162,163,180,181,190,191,192,193,196,197,198,199', {'typed': 'rader-f32'}),
}


def extra_pairs(variants):
    if 'thin8-nozero' in variants:
        return [('thin8-nozero', 'thin8')]
    if 'tiled' in variants:
        return [('tiled', 'natural'), ('reversed', 'natural'), ('reversed', 'tiled')]
    if 'rader384' in variants:
        return [('rader384', 'rader360'), ('rader384', 'fused')]
    if 'pad384' in variants:
        return [('pad384', 'pad360'), ('fused', 'pad384')]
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
    mode.add_argument('--powers', action='store_true', help='compare radix-8 matrix shapes and scratch initialization, 256 to 16384')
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
                      help='compare inline and separate Rader inner FFTs on one backend')
    mode.add_argument('--prime-tail', nargs='?', const='native', choices=('native', 'sse2', 'avx', 'fma', 'neon'),
                      help='compare overlapping f32 prime tails on the same backend (default native)')
    mode.add_argument('--f32-study', choices=F32_STUDIES, help='compare pre-rounded Rader spectra with production')
    parser.add_argument('--backend', choices=('neon', 'sse2'), help='backend for --f32-study')
    parser.add_argument('--perf', action='store_true', help='collect optional Linux counters after --powers')
    parser.add_argument('--accuracy', action='store_true', help='check each variant before timing')
    mode.add_argument('--rader-inner', action='store_true', help='measure Rader and its inner FFTs, comparing outlining on x86-64')
    parser.add_argument('--sizes', help='lengths or ranges, up to 20 lengths')
    parser.add_argument('--trials', type=int, default=4)
    parser.add_argument('--output', type=Path, default=ROOT / 'target/quick.json')
    args = parser.parse_args()
    if args.perf and not args.powers:
        parser.error('--perf requires --powers')
    machine = platform.machine()
    sample = RADER_INNER if args.rader_inner else SAMPLE
    experiments = {}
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
        sample = RADER_DIAG
    if args.prime_tail:
        sample = PRIME_TAIL
    if args.backend and not args.f32_study:
        parser.error('--backend requires --f32-study')
    if args.f32_study:
        # AVX production already uses a pre-rounded spectrum.
        if machine == 'x86_64' and args.backend != 'sse2':
            parser.error('x86-64 needs --backend sse2')
        sample, experiments = F32_STUDIES[args.f32_study]
    if args.powers:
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
    features = outline_variants(args.diagnose) if args.diagnose else {'default': []}
    if args.powers:
        features = POWER_FEATURES
    if args.extended:
        features['default'] = ['planner-audit-extended']
    backend = (args.tiles or args.convolution or args.bluestein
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
                if args.powers:
                    env.setdefault('RUST_MIN_STACK', '16777216')
                subprocess.run(cmd, cwd=ROOT, env=env, check=True)
            build(HARNESS, ROOT / 'target/quick', Path(tmp) / name, sizes, flags)
        references = ['sse'] if 'simd-audit-sse2' in features['default'] else ['auto']
        rows = {ref: [] for ref in references}
        for trial in range(args.trials):
            order = list(variants)
            if len(order) == 3:
                # Three trials per cycle give each plan each position.
                i = trial % 3
                order = order[i:] + order[:i]
                if trial % 6 >= 3:
                    order.reverse()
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
