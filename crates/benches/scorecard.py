#!/usr/bin/env python3
"""Build a seven-backend scorecard from one complete workflow run."""
import argparse
import csv
import json
import math
from pathlib import Path

from analyze_families import analyze


# Each metric is the median of within-trial ratios to automatic RustFFT.
BACKENDS = (
    ('NEON — Apple Silicon', 'apple', 'candidate'),
    ('NEON — Linux ARM', 'linux-arm', 'candidate'),
    ('SSE2', 'x86', 'candidate'),
    ('AVX', 'x86', 'avx'),
    ('AVX+FMA', 'x86', 'fma'),
    ('SSE2 + interleaved', 'x86', 'interleaved_base'),
    ('AVX+FMA + interleaved', 'x86', 'interleaved'),
)
CASES = {(n, precision, direction) for n in range(1, 201)
         for precision in ('f32', 'f64') for direction in ('forward', 'inverse')}


def collect(directory, revision):
    scores = {label: {} for label, _, _ in BACKENDS}
    for path in sorted(directory.glob('*/results.json')):
        meta = json.loads(path.read_text())['metadata']
        if meta['revision'] != revision or meta['dirty_checkout']:
            raise ValueError(f'{path}: expected a clean build of {revision}')
        host = (meta['platform'].split('-')[0], meta['machine'])
        platform = {('macOS', 'arm64'): 'apple', ('Linux', 'aarch64'): 'linux-arm',
                    ('Linux', 'x86_64'): 'x86'}.get(host)
        if not platform:
            raise ValueError(f'{path}: unexpected host {host}')
        rows = analyze(path)
        for label, runner, metric in BACKENDS:
            if platform != runner:
                continue
            for row in rows:
                case = row['size'], row['precision'], row['direction']
                ratio = row.get(metric + '_over_auto')
                if ratio is None or not math.isfinite(ratio) or ratio <= 0:
                    raise ValueError(f'{path}: missing or invalid {label} ratio for {case}')
                if case in scores[label]:
                    raise ValueError(f'{path}: duplicate {label} case {case}')
                scores[label][case] = ratio
    for label, cases in scores.items():
        if cases.keys() != CASES:
            raise ValueError(f'{label}: expected all {len(CASES)} cases, got {len(cases)}')
    return scores


def report(scores, revision, output):
    print(f'## Monarch vs RustFFT at `{revision[:7]}`\n')
    print('| Backend | Monarch wins | RustFFT wins | Ties | Monarch win rate |')
    print('|---|---:|---:|---:|---:|')
    with output.open('w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['revision', 'backend', 'cases', 'monarch_wins', 'rustfft_wins', 'ties', 'win_rate'])
        for label, cases in scores.items():
            wins = sum(r < 1 for r in cases.values())
            losses = sum(r > 1 for r in cases.values())
            ties = len(cases) - wins - losses
            rate = wins / len(cases)
            writer.writerow([revision, label, len(cases), wins, losses, ties, rate])
            print(f'| {label} | {wins} | {losses} | {ties} | {rate:.2%} |')
    print('\nEach row covers 200 lengths × two precisions × two directions. '
          'Lower median paired time wins. The Monarch benchmark consumes input and output arrays by value. '
          'RustFFT uses automatic planning and a timed input copy before the in-place FFT.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='downloaded artifacts with one directory per shard')
    parser.add_argument('--revision', required=True, help='full commit SHA expected in every shard')
    parser.add_argument('--csv', type=Path, required=True)
    args = parser.parse_args()
    report(collect(args.directory, args.revision), args.revision, args.csv)
