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

from sweep import HARNESS, ROOT, build, measure, reusable_trials, sizes_from_spec

POWERS = [1 << bits for bits in range(8, 15)]
POWER_FEATURES = {'default': ['planner-audit-power-eight'], 'thin8': ['planner-audit-power-thin'],
                  'nozero': ['planner-audit-power-nozero'],
                  'thin8-nozero': ['planner-audit-power-thin', 'planner-audit-power-nozero']}

# Small, prime, power of two, four-row, and pressure-sensitive transforms.
SAMPLE = '8,17,22,28,33,56,64,68,88,96,109,116,124,136,153,161,181,187'


def extra_pairs(variants):
    if 'thin8-nozero' in variants:
        return [('thin8-nozero', 'thin8')]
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
    parser.add_argument('--powers', action='store_true', help='compare radix-8 matrix shapes and scratch initialization, 256 to 16384')
    parser.add_argument('--perf', action='store_true', help='collect optional Linux counters after --powers')
    parser.add_argument('--accuracy', action='store_true', help='check each variant before timing')
    parser.add_argument('--sizes', help='lengths or ranges, up to 20 lengths')
    parser.add_argument('--trials', type=int, default=4)
    parser.add_argument('--output', type=Path, default=ROOT / 'target/quick.json')
    args = parser.parse_args()
    if args.perf and not args.powers:
        parser.error('--perf requires --powers')
    machine = platform.machine()
    if args.powers:
        if machine not in ('x86_64', 'arm64', 'aarch64'):
            parser.error('power studies need native x86-64 or ARM64 tiles')
        sizes = sizes_from_spec(args.sizes, limit=16384) if args.sizes else POWERS
        if not set(sizes).issubset(POWERS):
            parser.error('power studies require powers of two from 256 to 16384')
    else:
        sizes = sizes_from_spec(args.sizes or SAMPLE)
    if len(sizes) > 20 or args.trials < 2:
        parser.error('use at most 20 lengths and at least two trials')
    features = POWER_FEATURES if args.powers else {'default': []}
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
        rows = []
        for trial in range(args.trials):
            order = list(variants)
            if len(order) == 4:
                # Balance positions and immediate predecessors over four trials.
                order = [order[(trial + offset) % 4] for offset in (0, 1, 3, 2)]
            for name in order:
                rows.extend(measure(Path(tmp) / name, name, trial))
        print(f'{machine}  Monarch vs RustFFT auto')
        report(rows, variants, args.trials)
        result['references']['auto'] = rows
        if args.perf:
            result['perf'] = power_counters(Path(tmp), variants, sizes)
            if 'unavailable' in result['perf']:
                print('Skipping hardware counters.', result['perf']['unavailable'], file=sys.stderr)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
