#!/usr/bin/env python3
"""Build a five-backend scorecard from one complete workflow run."""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import median


# Keep the scorecard and the revision comparison on the same backends.
PRIMARY = {
    'apple': {'candidate': 'NEON — Apple Silicon'},
    'linux-arm': {'candidate': 'NEON — Linux ARM'},
    'x86': {'candidate': 'SSE2', 'avx_backend': 'AVX', 'avx_fma': 'AVX+FMA'},
}
METRICS = {'avx_backend': 'avx', 'avx_fma': 'fma'}
BACKENDS = tuple((label, host, METRICS.get(name, name))
                 for host, builds in PRIMARY.items() for name, label in builds.items())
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


def check_schedule(meta, scheduled, cost=False):
    expected = 'simd-audit-scheduled' if scheduled else None
    if cost:
        # Archived sweeps enabled the cost search on the candidate.
        if meta.get('candidate_feature') == 'planner-audit-cost' and meta.get('control_feature', '') is None:
            return
        if meta.get('control_feature') != 'planner-audit-standard':
            raise ValueError('expected the standard scheduler as the cost control')
        if 'candidate_feature' not in meta:
            raise ValueError('missing candidate feature for this scorecard')
    elif not scheduled and meta.get('control_feature') is not None:
        raise ValueError('unexpected control feature for this scorecard')
    if meta.get('candidate_feature') != expected:
        raise ValueError('unexpected candidate feature for this scorecard')


def collect(directory, revision, scheduled=False, cost=False):
    scores = {}
    for path in sorted(directory.glob('*/results.json')):
        document = json.loads(path.read_text())
        meta = document['metadata']
        check_schedule(meta, scheduled, cost)
        if meta['revision'] != revision or meta['dirty_checkout']:
            raise ValueError(f'{path}: expected a clean build of {revision}')
        platform = runner(meta)
        rows = reusable_rows(document)
        if not scores:
            scores = {label: {} for label, _, _ in BACKENDS}
        for label, host, metric in BACKENDS:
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


def report(scores, revision, output, scheduled=False, cost=False):
    planner = 'scheduled Monarch' if scheduled else 'Monarch'
    if cost:
        planner = 'Monarch with SIMD factor costs'
    print(f'## Reusable buffers — {planner} vs RustFFT at `{revision[:7]}`\n')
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
    print('Both libraries reuse the same aligned input and output buffers. '
          'RustFFT uses automatic planning and `process_immutable_with_scratch`.\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='downloaded artifacts with one directory per shard')
    parser.add_argument('--revision', required=True, help='full commit SHA expected in every shard')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--scheduled', action='store_true')
    mode.add_argument('--cost', action='store_true')
    parser.add_argument('--csv', type=Path, required=True)
    parser.add_argument('--cases-csv', type=Path, help='also save per-case median time ratios')
    args = parser.parse_args()
    scores = collect(args.directory, args.revision, args.scheduled, args.cost)
    report(scores, args.revision, args.csv, args.scheduled, args.cost)
    if args.cases_csv:
        with args.cases_csv.open('w', newline='') as file:
            writer = csv.writer(file)
            writer.writerow(['revision', 'backend', 'size', 'precision', 'direction', 'monarch_over_rustfft'])
            for label, cases in scores.items():
                for case, ratio in sorted(cases.items()):
                    writer.writerow([args.revision, label, *case, ratio])
