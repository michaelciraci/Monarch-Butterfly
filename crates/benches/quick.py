#!/usr/bin/env python3
"""Small performance checks using cached Cargo builds and paired trials."""
import argparse
import json
import os
import platform
import subprocess
from pathlib import Path
from statistics import geometric_mean, median
from tempfile import TemporaryDirectory

from sweep import HARNESS, ROOT, build, measure, reusable_trials, sizes_from_spec

# Small, prime, power of two, four-row, and pressure-sensitive transforms.
SAMPLE = '8,17,22,28,33,56,64,68,88,96,109,116,124,136,153,161,181,187'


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
                yield (n, precision, direction), ratios


def report(rows, variants, trials):
    cases = list(compare(rows, variants, trials))
    header = 'default/ref'
    for name in variants:
        if name != 'default':
            header += f'  {name}/ref  {name}/default'
    print('length type direction  ' + header)
    for (n, precision, direction), ratios in cases:
        print(f'{n:6} {precision}  {direction:9}', *(f'{x:11.3f}' for x in ratios))
    for precision in ('f32', 'f64'):
        groups = [r for (_, p, _), r in cases if p == precision]
        print(f'{precision} geometric mean  ', *(f'{geometric_mean(c):11.3f}' for c in zip(*groups)))
        print(f'{precision} wins / {len(groups):2}       ', *(f'{sum(x < 1 for x in c):11}' for c in zip(*groups)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--accuracy', action='store_true', help='check accuracy before timing')
    parser.add_argument('--sizes', help='lengths or ranges, up to 20 lengths')
    parser.add_argument('--trials', type=int, default=4)
    parser.add_argument('--output', type=Path, default=ROOT / 'target/quick.json')
    args = parser.parse_args()
    machine = platform.machine()
    sizes = sizes_from_spec(args.sizes or SAMPLE)
    if len(sizes) > 20 or args.trials < 2:
        parser.error('use at most 20 lengths and at least two trials')
    variants = {'default': dict(sizes=sizes)}
    result = dict(machine=machine, trials=args.trials, variants=variants, references={})
    if args.accuracy:
        subprocess.run(['cargo', 'test', '--release', '--lib', '--test', 'accuracy'], cwd=ROOT,
                       env=dict(os.environ, FFT_SIZES=','.join(map(str, sizes))), check=True)
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / 'default'
        build(HARNESS, ROOT / 'target/quick', binary, sizes, os.environ.get('RUSTFLAGS', ''))
        rows = []
        for trial in range(args.trials):
            rows.extend(measure(binary, 'default', trial))
    print(f'{machine}  Monarch vs RustFFT auto')
    report(rows, variants, args.trials)
    result['references']['auto'] = rows
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
