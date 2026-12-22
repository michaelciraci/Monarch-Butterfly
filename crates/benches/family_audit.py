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
SSE_ONLY = ('grouped',)
TARGETS = {
    'inverse': [3, 5, 7, 9, 11, 13],
    'radix3': [n for n in MIXED if factors(n)[-1] == 3],
    'blocked': [n for n in range(53, 201) if factors(n) == [n]
                and planner(n, 'f32', True) == 'odd-butterfly'],
    'grouped': [131, 151],
}
CONTROLS = {
    'inverse': [4, 6, 8, 10, 12, 16, 17],
    'radix3': [32, 35, 64, 128],
    'blocked': [47, 181, 191],
    'grouped': [109, 127, 130, 150, 163, 197, 199],
}


def variant_name(study):
    # Inverse swaps are already in production, so the flag selects the baseline.
    return 'legacy-inverse' if study == 'inverse' else study


def configuration(study, backend):
    if study in SSE_ONLY and backend != 'sse2':
        raise ValueError('this experiment requires the SSE2 backend')
    sizes = sorted(TARGETS[study] + CONTROLS[study])
    # Recheck the AVX+FMA timing outliers with unchanged mixed kernels.
    if study == 'inverse' and backend != 'native':
        sizes.extend([88, 110])
    if len(sizes) > 20 or len(sizes) != len(set(sizes)):
        raise ValueError('expected at most 20 distinct lengths')
    flags = [] if backend == 'native' else ['simd-audit-' + backend]
    experimental = flags + ['planner-audit-' + variant_name(study)]
    before, after = (experimental, flags) if study == 'inverse' else (flags, experimental)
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
    reference = 'sse' if backend == 'sse2' else 'auto'
    samples = []
    with TemporaryDirectory() as tmp:
        run_group(Path(tmp), builds, sizes, TRIALS, samples, [], reference=reference)
    return dict(study=study, backend=backend, reference=reference, machine=platform.machine(), system=platform.system(),
                variants=variants, trials=TRIALS, samples=samples)


def is_target(doc, n, precision, direction):
    study = doc['study']
    if n not in TARGETS[study]:
        return False
    if study in SSE_ONLY:
        return precision == 'f64'
    if study == 'inverse':
        if doc['machine'] == 'x86_64':
            # All three x86 backends share the same standalone preferences.
            backend = 'SSE2'
        elif doc['machine'] in ('aarch64', 'arm64'):
            backend = {'Linux': 'NEON — Linux ARM', 'Darwin': 'NEON — Apple Silicon'}.get(doc['system'])
        else:
            backend = None
        return planner(n, precision, True, backend, direction) == 'swapped-pairs'
    if study == 'blocked':
        return planner(n, precision, True) == 'odd-butterfly'
    return True


def cases(doc):
    study = doc['study']
    if doc['variants'] != configuration(study, doc['backend']) or doc['trials'] != TRIALS:
        raise ValueError('unexpected benchmark configuration')
    times = reusable_trials(doc['samples'], doc['variants'], TRIALS)
    for n in doc['variants']['default']['sizes']:
        for precision in ('f32', 'f64'):
            for direction in ('forward', 'inverse'):
                group = 'target' if is_target(doc, n, precision, direction) else 'control'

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
    print('RustFFT reference', 'SSE4.1' if doc.get('reference') == 'sse' else 'automatic', end='\n\n')
    print('Group | Type | Cases | Wins before | Wins after | Gained | Lost | Time | Faster every trial | >5% slower every trial | RustFFT drift')
    print('---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:')
    for group in ('target', 'control'):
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
