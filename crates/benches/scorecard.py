#!/usr/bin/env python3
"""Score every backend measured by a sweep. Each one needs all 800 cases."""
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
                ('Linux', 'x86_64'): 'x86', ('macOS', 'x86_64'): 'x86'}.get(host)
    if not platform:
        raise ValueError(f'unexpected host {host}')
    return platform


def check_revision_build(meta):
    if 'candidate_feature' in meta or 'control_feature' in meta:
        raise ValueError('expected revision benchmarks without planner overrides')


def collect(directory, revision, *, sse=False, auto=False):
    backends = BACKENDS
    if sse:
        backends = (('SSE2 vs SSE4.1', 'x86', 'candidate'),)
    elif not auto:
        backends = tuple(('SSE2 vs SSE4.1' if label == 'SSE2' else label, host, metric)
                         for label, host, metric in BACKENDS)
    scores = {}
    for path in sorted(directory.glob('*/results.json')):
        document = json.loads(path.read_text())
        meta = document['metadata']
        check_revision_build(meta)
        if meta['revision'] != revision or meta['dirty_checkout']:
            raise ValueError(f'{path}: expected a clean build of {revision}')
        platform = runner(meta)
        if sse and platform != 'x86':
            continue
        if platform == 'x86' and not auto and 'candidate' in meta['variants']:
            variant = meta['variants']['candidate']
            if variant.get('flags') != '-C target-cpu=x86-64' or 'rustfft_sse' not in document:
                raise ValueError(f'{path}: expected forced SSE2 and RustFFT SSE4.1')
            # Replace complete trial pairs, never just the denominator.
            if sse:
                document = dict(metadata=dict(meta, variants={'candidate': variant}),
                                reusable=document['rustfft_sse'])
            else:
                others = [r for r in document['reusable'] if r['implementation'] != 'candidate']
                document = dict(document, reusable=others + document['rustfft_sse'])
        rows = reusable_rows(document)
        measured = {METRICS.get(name, name) for name in meta['variants']}
        for label, host, metric in backends:
            if platform != host or metric not in measured:
                continue
            scores.setdefault(label, {})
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
    return {label: scores[label] for label, _, _ in backends if label in scores}


def report(scores, revision, output, *, auto=False):
    mode = 'automatic reference' if auto else '128-bit SSE reference'
    print(f'## Reusable buffers — Monarch vs RustFFT ({mode}) at `{revision[:7]}`\n')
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
    if not auto:
        print('Monarch SSE2 and RustFFT SSE4.1 use 128-bit backends. That build targets plain x86-64.')
    print('All other comparisons use automatic planning. ' if not auto else 'RustFFT uses automatic planning. ',
          'Both libraries reuse aligned buffers with RustFFT `process_immutable_with_scratch`.\n', sep='')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='downloaded artifacts with one directory per shard')
    parser.add_argument('--revision', required=True, help='full commit SHA expected in every shard')
    parser.add_argument('--csv', type=Path, required=True)
    parser.add_argument('--cases-csv', type=Path, help='also save per-case median time ratios')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--auto', action='store_true', help='use unrestricted RustFFT for every backend')
    mode.add_argument('--sse', action='store_true', help='score forced SSE2 against RustFFT SSE4.1')
    args = parser.parse_args()
    scores = collect(args.directory, args.revision, sse=args.sse, auto=args.auto)
    report(scores, args.revision, args.csv, auto=args.auto)
    if args.cases_csv:
        with args.cases_csv.open('w', newline='') as file:
            writer = csv.writer(file)
            writer.writerow(['revision', 'backend', 'size', 'precision', 'direction', 'monarch_over_rustfft'])
            for label, cases in scores.items():
                for case, ratio in sorted(cases.items()):
                    writer.writerow([args.revision, label, *case, ratio])
