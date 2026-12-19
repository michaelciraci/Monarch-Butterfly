#!/usr/bin/env python3
"""Small performance checks using cached Cargo builds and paired trials."""
import argparse
import json
import platform
from pathlib import Path
from statistics import geometric_mean, median
from tempfile import TemporaryDirectory

from sweep import HARNESS, ROOT, build, measure, reusable_trials, sizes_from_spec

# Small, prime, power of two, four-row, and pressure-sensitive transforms.
SAMPLE = '8,17,22,28,33,56,64,68,88,96,109,116,124,136,153,161,181,187'
# Include small controls and factor pairs on both sides of each heuristic.
COLUMNS = '28,55,77,81,88,95,108,120,136,145,153,155,161,170,171,187,190,192'
# Include every square interleaved plan alongside rectangular and prime controls.
PORTABLE = '8,16,25,32,49,55,64,68,81,96,100,109,121,136,144,153,169,181'
NATIVE = '10,12,14,15,18,21,55,64,92,114,116,124,138,139,145,155,161,186,190,191'
SQUARES = '16,25,49,64,81,100,121,144,169'
RADER_INNER = '96,97,108,109,138,139,180,181,190,191,192,193'
PRIMES = '17,29,41,53,59,61,67,71,73,79,97,103,109,137,163,181,193,199'


def cost_sizes(machine, backend):
    # Include changed inner transforms alongside their Rader callers.
    if backend == 'sse2':
        return '27,30,36,40,45,48,54,56,84,96,97'
    if machine == 'x86_64':
        return '27,30,45,54,56,72,73,80,84,90,96,97,108,112,113,126,140,144,196,197'
    return '27,30,36,45,54,60,61,72,73,80,84,96,97,112,113,168,192,193,196'


def paired_columns(variants):
    if 'arithmetic' in variants:
        yield 'arithmetic', 'split4'
    if 'outlined' in variants:
        yield 'outlined', 'scheduled'
        yield 'outlined', 'interleaved_outlined'
    if 'tiles' in variants:
        yield 'tiles', 'overlap'
        yield 'scheduled', 'tiles'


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
                for a, b in paired_columns(variants):
                    paired = zip(samples(a), samples(b))
                    ratios.append(median(a[0] / b[0] for a, b in paired))
                yield (n, precision, direction), ratios


def report(rows, variants, trials):
    cases = list(compare(rows, variants, trials))
    header = 'control/ref' if len(variants) > 1 else 'default/ref'
    for label in variants:
        if label != 'default':
            header += f'  {label}/ref  {label}/control'
    for a, b in paired_columns(variants):
        header += f'  {a}/{b}'
    print('length type direction  ' + header)
    for (n, precision, direction), ratios in cases:
        print(f'{n:6} {precision}  {direction:9}', *(f'{x:11.3f}' for x in ratios))
    for precision in ('f32', 'f64'):
        groups = [r for (_, p, _), r in cases if p == precision]
        print(f'{precision} geometric mean  ', *(f'{geometric_mean(c):11.3f}' for c in zip(*groups)))
        print(f'{precision} wins / {len(groups):2}       ', *(f'{sum(x < 1 for x in c):11}' for c in zip(*groups)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--cost', choices=['native', 'sse2'], help='compare SIMD factor costs with the standard scheduler')
    mode.add_argument('--portable', action='store_true', help='compare intrinsic and portable interleaved rows')
    mode.add_argument('--square-layouts', action='store_true', help='test twiddle rows and tiled transpose against the column loop')
    mode.add_argument('--split-blocks', action='store_true', help='compare split rows with full and four-column loops')
    mode.add_argument('--native-split', action='store_true', help='compare intrinsics, overlapping columns, native tiles and scheduled tiles')
    mode.add_argument('--split-arithmetic', action='store_true', help='compare split butterfly arithmetic with intrinsics, loop and Split4')
    mode.add_argument('--rader-inner', action='store_true', help='compare inline and outlined inner FFTs in Rader')
    mode.add_argument('--rader', action='store_true', help='pair interleaved Rader with the previous prime plans')
    mode.add_argument('--columns', action='store_true', help='pair narrow f64 with four columns on SSE2 or NEON')
    parser.add_argument('--sizes', help='lengths or ranges, up to 20 lengths')
    parser.add_argument('--trials', type=int, default=4, help='default 4')
    parser.add_argument('--output', type=Path, default=ROOT / 'target/quick.json')
    args = parser.parse_args()
    machine = platform.machine()
    sample = PRIMES if args.rader else COLUMNS if args.columns else SAMPLE
    if args.portable:
        sample = PORTABLE
    layout_mode = args.square_layouts or args.split_blocks or args.split_arithmetic or args.native_split or args.rader_inner
    if layout_mode:
        sample = NATIVE if args.native_split else SQUARES
    if args.rader_inner:
        sample = RADER_INNER
    if args.cost:
        if machine not in ('arm64', 'aarch64', 'x86_64') or (args.cost == 'sse2' and machine != 'x86_64'):
            parser.error('cost comparison requires native ARM or x86_64, or SSE2 on x86_64')
        sample = cost_sizes(machine, args.cost)
    sizes = sizes_from_spec(args.sizes or sample)
    if len(sizes) > 20 or args.trials < 2:
        parser.error('use at most 20 lengths and at least two trials')
    features = {'default': []}
    references = ['auto']
    if args.cost:
        if args.cost == 'sse2':
            features['default'] = ['simd-audit-sse2']
            references.append('sse')
        features['cost'] = features['default'].copy()
        features['default'].append('planner-audit-standard')
    if args.portable or layout_mode:
        if machine not in ('arm64', 'aarch64', 'x86_64'):
            parser.error('portable comparison requires the interleaved planner on x86_64 or aarch64')
        features['default'] = ['simd-audit-interleaved']
    if args.square_layouts or args.split_blocks:
        features['default'] = ['simd-audit-portable-loop']
        features['roots'] = ['simd-audit-twiddle-rows']
    if args.rader_inner:
        features['scheduled'] = []
        features['interleaved_outlined'] = ['simd-audit-interleaved', 'planner-audit-outline']
        features['outlined'] = ['planner-audit-outline']
    if args.native_split:
        features['overlap'] = ['simd-audit-native-split']
        features['tiles'] = ['simd-audit-tiles']
        features['scheduled'] = ['simd-audit-scheduled']
    if args.split_arithmetic:
        features['loop'] = ['simd-audit-portable-loop']
        features['split4'] = ['simd-audit-split-4']
        features['arithmetic'] = ['simd-audit-split-arithmetic']
    if args.split_blocks:
        features['split'] = ['simd-audit-split']
        features['split4'] = ['simd-audit-split-4']
    if args.square_layouts:
        features['tiled'] = ['simd-audit-tiled']
        features['both'] = features['roots'] + features['tiled']
    if args.portable:
        features['unrolled'] = ['simd-audit-portable']
        features['from_fn'] = ['simd-audit-portable-from-fn']
        features['loop'] = ['simd-audit-portable-loop']
    if args.rader:
        features['default'] = ['planner-audit-prime-control']
        features['rader'] = ['planner-audit-rader']
    if args.columns:
        if machine == 'x86_64':
            features['default'] = ['simd-audit-sse2']
            references.append('sse')
        elif machine not in ('arm64', 'aarch64'):
            parser.error('column comparison requires x86_64 or aarch64')
        features['narrow'] = features['default'] + ['planner-audit-columns']
        features['default'].append('planner-audit-four')
    variants = {k: dict(sizes=sizes, features=v) for k, v in features.items()}
    result = dict(machine=machine, trials=args.trials, variants=variants, references={})
    with TemporaryDirectory() as tmp:
        for name, flags in features.items():
            build(HARNESS, ROOT / 'target/quick', Path(tmp) / name, sizes, flags)
        for reference in references:
            rows = []
            for trial in range(args.trials):
                order = list(variants)
                if args.portable or layout_mode:
                    # Williams design. Every build occupies each position once
                    # and follows every other build once per four trials.
                    order = [order[(trial + i) % 4] for i in (0, 1, 3, 2)]
                elif trial % 2:
                    order.reverse()
                for name in order:
                    rows.extend(measure(Path(tmp) / name, name, trial, reference))
            print(f'{machine}  Monarch {features["default"] or "auto"} vs RustFFT {reference}')
            report(rows, variants, args.trials)
            result['references'][reference] = rows
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
