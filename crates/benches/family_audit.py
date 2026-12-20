"""Isolated, paired comparisons of experimental FFT plans against production."""
import argparse
import csv
import json
import os
import platform
import subprocess
import sys
from pathlib import Path
from statistics import geometric_mean, median
from tempfile import TemporaryDirectory

from analyze_families import factors, planner
from sweep import HARNESS, ROOT, reusable_trials, run_group

TRIALS = 6
MIXED = [n for n in range(2, 201) if planner(n, 'f32', True) == 'interleaved-mixed']
SSE_ONLY = ('smooth', 'eleven', 'fused')
TARGETS = {
    'padded': [83, 107, 167, 179],
    'product': [n for n in range(100, 201) if planner(n, 'f32', True) == 'interleaved-rader'],
    'fused': [n for n in MIXED if factors(n)[-1] == 3],
    'radix25': [125, 175],
    'smooth': [n for n in MIXED if factors(n)[-1] == 3],
    'prime': [n for n in range(53, 201) if factors(n) == [n]
              and planner(n, 'f32', True) == 'odd-butterfly'],
    'small': [5, 6],
    'eleven': [n for n in MIXED if factors(n)[-1] == 11],
}
# Check that existing mixed plans and their Rader callers stay stable.
RELATED = {'radix25': [50, 75, 100, 150, 200, 101, 151]}
CONTROLS = {
    'padded': [67, 101, 149, 173],
    'product': [97, 102, 112, 162],
    'fused': [32, 35, 73, 109],
    'radix25': [25, 96, 113],
    'smooth': [32, 35, 73, 109],
    'prime': [47, 181, 191],
    'small': [4, 7, 8, 9, 10, 11, 12, 13, 16],
    'eleven': [32, 35, 67, 89],
}


def configuration(study, backend):
    if study in SSE_ONLY and backend != 'sse2':
        raise ValueError('this experiment requires the SSE2 backend')
    sizes = sorted(TARGETS[study] + RELATED.get(study, []) + CONTROLS[study])
    if len(sizes) > 20 or len(sizes) != len(set(sizes)):
        raise ValueError('expected at most 20 distinct lengths')
    flags = [] if backend == 'native' else ['simd-audit-' + backend]
    before, after = flags, flags
    if study in ('small', 'radix25'):
        before = flags + ['planner-audit-legacy-' + study]
    else:
        after = flags + ['planner-audit-' + study]
    return dict(default=dict(sizes=sizes, features=before), candidate=dict(sizes=sizes, features=after))


def measure(study, backend):
    if backend != 'native' and platform.machine() != 'x86_64':
        raise ValueError('forced x86 SIMD requires x86-64')
    variants = configuration(study, backend)
    sizes = variants['default']['sizes']
    flags = ','.join(variants['candidate']['features'])
    subprocess.run(['cargo', 'test', '--release', '--features', flags, '--lib', '--test', 'accuracy'],
                   cwd=ROOT, stdout=sys.stderr, env=dict(os.environ, FFT_SIZES=','.join(map(str, sizes))), check=True)
    builds = {name: (HARNESS, variant['features']) for name, variant in variants.items()}
    samples = []
    with TemporaryDirectory() as tmp:
        run_group(Path(tmp), builds, sizes, TRIALS, samples, [])
    return dict(study=study, backend=backend, machine=platform.machine(),
                variants=variants, trials=TRIALS, samples=samples)


def cases(doc):
    study = doc['study']
    if doc['variants'] != configuration(study, doc['backend']) or doc['trials'] != TRIALS:
        raise ValueError('unexpected benchmark configuration')
    times = reusable_trials(doc['samples'], doc['variants'], TRIALS)
    for n in doc['variants']['default']['sizes']:
        for precision in ('f32', 'f64'):
            group = 'target' if n in TARGETS[study] else 'control'
            if n in RELATED.get(study, []):
                group = 'related'
            if study == 'small' and n == 5 and (precision != 'f32' or doc['machine'] != 'x86_64'):
                group = 'control'
            if study == 'prime' and planner(n, precision, True) != 'odd-butterfly':
                group = 'control'
            for direction in ('forward', 'inverse'):
                def series(name):
                    return [times[name, n, precision, direction, i] for i in range(1, TRIALS + 1)]
                before, after = series('default'), series('candidate')
                ratios = [b / a for (a, _), (b, _) in zip(before, after)]
                yield dict(group=group, size=n, precision=precision, direction=direction,
                           before=median(t / r for t, r in before), after=median(t / r for t, r in after),
                           ratio=median(ratios), drift=median(b / a for (_, a), (_, b) in zip(before, after)),
                           faster=sum(r < 1 for r in ratios), over_5=sum(r > 1.05 for r in ratios))


def report(doc, output):
    rows = list(cases(doc))
    with output.open('w', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print('Group | Type | Cases | Wins before | Wins after | Gained | Lost | Time | Faster every trial | >5% slower every trial | RustFFT drift')
    print('---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:')
    for group in ('target', 'related', 'control'):
        for p in ('f32', 'f64'):
            selected = [r for r in rows if r['group'] == group and r['precision'] == p]
            if not selected:
                continue
            print(group, p, len(selected), sum(r['before'] < 1 for r in selected),
                  sum(r['after'] < 1 for r in selected),
                  sum(r['after'] < 1 <= r['before'] for r in selected),
                  sum(r['before'] < 1 <= r['after'] for r in selected),
                  f"{geometric_mean(r['ratio'] for r in selected) - 1:+.2%}",
                  sum(r['faster'] == TRIALS for r in selected), sum(r['over_5'] == TRIALS for r in selected),
                  f"{geometric_mean(r['drift'] for r in selected) - 1:+.2%}", sep=' | ')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('study', choices=TARGETS)
    parser.add_argument('backend', choices=['native', 'sse2', 'avx', 'fma'])
    parser.add_argument('directory', type=Path)
    parser.add_argument('--replay', action='store_true', help='rebuild report from saved samples')
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    raw = args.directory / 'samples.json'
    if args.replay:
        doc = json.loads(raw.read_text())
        if (doc['study'], doc['backend']) != (args.study, args.backend):
            parser.error('artifact does not match requested study and backend')
    else:
        doc = measure(args.study, args.backend)
        raw.write_text(json.dumps(doc, indent=2) + '\n')
    report(doc, args.directory / 'cases.csv')


if __name__ == '__main__':
    main()
