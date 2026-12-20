#!/usr/bin/env python3
"""Small performance checks using cached Cargo builds and paired trials."""
import argparse
import json
import platform
from pathlib import Path
from statistics import geometric_mean, median
from tempfile import TemporaryDirectory

from analyze_families import factors
from sweep import HARNESS, ROOT, build, measure, reusable_trials, sizes_from_spec

# Small, prime, power of two, four-row, and pressure-sensitive transforms.
SAMPLE = '8,17,22,28,33,56,64,68,88,96,109,116,124,136,153,161,181,187'
RADER_INNER = '96,97,108,109,138,139,180,181,190,191,192,193'
# Prime outer lengths with a 2p or 4p inner transform, p prime above 31.
RADER_TARGETS = sorted(h * p + 1 for h in (2, 4) for p in range(32, 200 // h + 1)
                       if factors(p) == [p] and factors(h * p + 1) == [h * p + 1])
# Include the standalone inner transforms and two existing Rader pairs.
RADER_PLAN = ','.join(str(m) for n in sorted(RADER_TARGETS + [113, 191]) for m in (n - 1, n))
SSE2_COLUMNS = '60,61,70,71,72,73,78,79,88,89,96,97,112,113'

SSE2_VARIANTS = {
    'default': ['simd-audit-sse2'],
    'single': ['planner-audit-columns'],
    'outlined': ['simd-audit-sse2', 'planner-audit-outline'],
    'both': ['planner-audit-columns', 'planner-audit-outline'],
}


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
                if 'both' in variants:
                    for other in ('single', 'outlined'):
                        ratios.append(median(b[0] / a[0] for a, b in zip(samples(other), samples('both'))))
                yield (n, precision, direction), ratios


def report(rows, variants, trials):
    cases = list(compare(rows, variants, trials))
    header = 'default/ref'
    for name in variants:
        if name != 'default':
            header += f'  {name}/ref  {name}/default'
    if 'both' in variants:
        header += '  both/single  both/outlined'
    print('length type direction  ' + header)
    for (n, precision, direction), ratios in cases:
        print(f'{n:6} {precision}  {direction:9}', *(f'{x:11.3f}' for x in ratios))
    if 'expanded' in variants:
        for label, targets in [('Rader candidates', True), ('Controls', False)]:
            selected = [(key, ratios) for key, ratios in cases if (key[0] in RADER_TARGETS) == targets]
            if selected:
                print(label)
                summarize(selected)
    else:
        summarize(cases)


def summarize(cases):
    for precision in ('f32', 'f64'):
        groups = [r for (_, p, _), r in cases if p == precision]
        print(f'{precision} geometric mean  ', *(f'{geometric_mean(c):11.3f}' for c in zip(*groups)))
        print(f'{precision} wins / {len(groups):2}       ', *(f'{sum(x < 1 for x in c):11}' for c in zip(*groups)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--sse2-columns', action='store_true', help='compare SSE2 Rader inner column schedules with and without outlining')
    mode.add_argument('--rader-plan', choices=('native', 'sse2', 'avx', 'fma'),
                      help='compare expanded Rader selection against the same backend')
    mode.add_argument('--rader-inner', action='store_true', help='measure Rader and its inner FFTs, comparing outlining on x86-64')
    parser.add_argument('--sizes', help='lengths or ranges, up to 20 lengths')
    parser.add_argument('--trials', type=int, default=4, help='default 4')
    parser.add_argument('--output', type=Path, default=ROOT / 'target/quick.json')
    args = parser.parse_args()
    machine = platform.machine()
    sample = RADER_INNER if args.rader_inner else SAMPLE
    if args.sse2_columns:
        sample = SSE2_COLUMNS
    if args.rader_plan:
        sample = RADER_PLAN
    sizes = sizes_from_spec(args.sizes or sample)
    if len(sizes) > 20 or args.trials < 2:
        parser.error('use at most 20 lengths and at least two trials')
    features = {'default': []}
    if args.sse2_columns:
        if machine != 'x86_64':
            parser.error('--sse2-columns requires x86-64')
        features = SSE2_VARIANTS
    if args.rader_inner and machine == 'x86_64':
        features['outlined'] = ['planner-audit-outline']
    if args.rader_plan:
        if args.rader_plan != 'native' and machine != 'x86_64':
            parser.error('forced SIMD backends require x86-64')
        flags = [] if args.rader_plan == 'native' else ['simd-audit-' + args.rader_plan]
        features = {'default': flags, 'expanded': flags + ['planner-audit-rader-plan']}
    variants = {k: dict(sizes=sizes, features=v) for k, v in features.items()}
    result = dict(machine=machine, trials=args.trials, variants=variants, references={})
    with TemporaryDirectory() as tmp:
        for name, flags in features.items():
            build(HARNESS, ROOT / 'target/quick', Path(tmp) / name, sizes, flags)
        rows = []
        for trial in range(args.trials):
            order = list(variants)
            if args.sse2_columns:
                # Balance positions and immediate predecessors over four trials.
                order = [order[(trial + offset) % 4] for offset in (0, 1, 3, 2)]
            elif trial % 2:
                order.reverse()
            for name in order:
                rows.extend(measure(Path(tmp) / name, name, trial))
        print(f'{machine}  Monarch vs RustFFT auto')
        report(rows, variants, args.trials)
        result['references']['auto'] = rows
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
