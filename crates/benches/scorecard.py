#!/usr/bin/env python3
"""Build a seven-backend scorecard from one complete workflow run."""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import median

from analyze_families import analyze


# Keep the two scorecards and the revision comparison on the same backends.
PRIMARY = {
    'apple': {'candidate': 'NEON — Apple Silicon'},
    'linux-arm': {'candidate': 'NEON — Linux ARM'},
    'x86': {'candidate': 'SSE2', 'avx_backend': 'AVX', 'avx_fma': 'AVX+FMA'},
}
METRICS = {'avx_backend': 'avx', 'avx_fma': 'fma'}
PRIMARY_ROWS = tuple((label, host, METRICS.get(name, name))
                     for host, builds in PRIMARY.items() for name, label in builds.items())
BACKENDS = PRIMARY_ROWS + (
    ('SSE2 (split control)', 'x86', 'split_base'),
    ('AVX+FMA (split control)', 'x86', 'split_fma'),
)
# Before promotion, the extra x86 rows measured the opt-in interleaved planner.
LEGACY_BACKENDS = PRIMARY_ROWS + (
    ('SSE2 + interleaved', 'x86', 'interleaved_base'),
    ('AVX+FMA + interleaved', 'x86', 'interleaved'),
)
CASES = {(n, precision, direction) for n in range(1, 201)
         for precision in ('f32', 'f64') for direction in ('forward', 'inverse')}


def reusable_trials(samples, variants, trials):
    """Validate the exact trial grid before aggregating or pairing builds."""
    expected = {(name, n, precision, direction, trial)
                for name, variant in variants.items() for n in variant['sizes']
                for precision in ('f32', 'f64') for direction in ('forward', 'inverse')
                for trial in range(1, trials + 1)}
    timings = {}
    for row in samples:
        case = row['size'], row['precision'], row['direction']
        name = row['implementation']
        key = name, *case, row['trial']
        if key not in expected:
            raise ValueError(f'duplicate or unexpected reusable trial: {key}')
        expected.remove(key)
        times = row['monarch_ns'], row['rustfft_ns']
        if any(not math.isfinite(t) or t <= 0 for t in times):
            raise ValueError(f'invalid reusable timing: {key}')
        timings[key] = times
    if expected:
        raise ValueError(f'missing reusable trial: {min(expected)}')
    return timings


def reusable_rows(document):
    """Pair each Monarch trial with the RustFFT run inside that same process."""
    meta = document['metadata']
    if meta.get('reusable_reference') != 'process_immutable_with_scratch':
        raise ValueError('expected a reusable-buffer sweep with immutable RustFFT')
    ratios = {}
    timings = reusable_trials(document['reusable'], meta['variants'], meta['trials'])
    for (name, n, precision, direction, _), (monarch, rustfft) in timings.items():
        metric = METRICS.get(name, name)
        ratios.setdefault((n, precision, direction), {}).setdefault(metric, []).append(monarch / rustfft)
    return [dict(size=n, precision=p, direction=d,
                 **{metric + '_over_auto': median(values) for metric, values in metrics.items()})
            for (n, p, d), metrics in sorted(ratios.items())]


def runner(meta):
    host = (meta['platform'].split('-')[0], meta['machine'])
    platform = {('macOS', 'arm64'): 'apple', ('Linux', 'aarch64'): 'linux-arm',
                ('Linux', 'x86_64'): 'x86'}.get(host)
    if not platform:
        raise ValueError(f'unexpected host {host}')
    return platform


def collect(directory, revision, reusable=False):
    scores = {}
    for path in sorted(directory.glob('*/results.json')):
        document = json.loads(path.read_text())
        meta = document['metadata']
        if meta['revision'] != revision or meta['dirty_checkout']:
            raise ValueError(f'{path}: expected a clean build of {revision}')
        platform = runner(meta)
        rows = reusable_rows(document) if reusable else analyze(path)
        backends = LEGACY_BACKENDS if 'interleaved_base' in meta['variants'] else BACKENDS
        if not scores:
            scores = {label: {} for label, _, _ in backends}
        elif scores.keys() != {label for label, _, _ in backends}:
            raise ValueError(f'{path}: inconsistent planner variants across shards')
        for label, host, metric in backends:
            if platform != host:
                continue
            for row in rows:
                case = row['size'], row['precision'], row['direction']
                ratio = row.get(metric + '_over_auto')
                if ratio is None or not math.isfinite(ratio) or ratio <= 0:
                    raise ValueError(f'{path}: missing or invalid {label} ratio for {case}')
                if case in scores[label]:
                    raise ValueError(f'{path}: duplicate {label} case {case}')
                scores[label][case] = ratio
    if not scores:
        raise ValueError('no scorecard shards found')
    for label, cases in scores.items():
        if cases.keys() != CASES:
            raise ValueError(f'{label}: expected all {len(CASES)} cases, got {len(cases)}')
    return scores


def report(scores, revision, output, reusable=False):
    title = 'Reusable buffers' if reusable else 'Historical by-value workload'
    print(f'## {title} — Monarch vs RustFFT at `{revision[:7]}`\n')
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
          'The median within-trial time ratio determines the winner.')
    if 'SSE2 (split control)' in scores:
        print('The first five rows use the current planner. The two split controls disable '
              'interleaved kernels on the same x86 backends.')
    if reusable:
        print('Both libraries reuse the same aligned input and output buffers. '
              'RustFFT uses automatic planning and `process_immutable_with_scratch`.\n')
    else:
        print('The Monarch benchmark consumes arrays by value. RustFFT uses automatic planning '
              'and a timed input copy before the in-place FFT.\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='downloaded artifacts with one directory per shard')
    parser.add_argument('--revision', required=True, help='full commit SHA expected in every shard')
    parser.add_argument('--csv', type=Path, required=True)
    parser.add_argument('--reusable', action='store_true', help='score the paired reusable-buffer trials')
    parser.add_argument('--cases-csv', type=Path, help='also save per-case median time ratios')
    args = parser.parse_args()
    scores = collect(args.directory, args.revision, args.reusable)
    report(scores, args.revision, args.csv, args.reusable)
    if args.cases_csv:
        with args.cases_csv.open('w', newline='') as file:
            writer = csv.writer(file)
            writer.writerow(['revision', 'backend', 'size', 'precision', 'direction', 'monarch_over_rustfft'])
            for label, cases in scores.items():
                for case, ratio in sorted(cases.items()):
                    writer.writerow([args.revision, label, *case, ratio])
