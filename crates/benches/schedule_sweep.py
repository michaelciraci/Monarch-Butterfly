"""Repeat SSE2 f32 validation and compare generic composite kernels on x86."""
import argparse
import csv
import json
import os
import platform
import subprocess
from collections import defaultdict
from pathlib import Path
from statistics import geometric_mean, median
from tempfile import TemporaryDirectory

from analyze_families import INTERLEAVED_SIZES, RADICES, factors, planner
from scorecard import reusable_trials
from sweep import HARNESS, ROOT, command, run_group

TARGETS = sorted(n for n in INTERLEAVED_SIZES if n & (n - 1))
CONTROLS = (32, 109, 191)
COMPOSITES = [n for n in range(1, 201) if planner(n, 'f32', True) == 'composite']
SSE_SHARDS = 4
SHARDS = SSE_SHARDS + 2
TRIALS = 6


def batches(shard):
    # Repeat identical batches on each runner, including unchanged controls.
    if shard < SSE_SHARDS:
        for i in range(7):
            yield f'four-{i}', sorted(TARGETS[i::7] + list(CONTROLS)), {
                'default': ['simd-audit-sse2'], 'four': ['planner-audit-four']}
    else:
        for i in range(2):
            sizes = sorted(COMPOSITES[i::2] + list(CONTROLS))
            for backend in ('sse2', 'avx', 'fma'):
                flags = ['simd-audit-' + backend]
                yield f'{backend}-{i}', sizes, {
                    'default': flags, 'composite': flags + ['planner-audit-composite']}


def shape(n):
    if n in CONTROLS:
        return 0, 0
    if n in COMPOSITES:
        w = max(factors(n))
        if w <= 31:
            w = 25
        return n // w, w
    return max((h, n // h) for h in RADICES if n % h == 0 and n // h in RADICES
               and n // h >= max(4, h))


def measure_shard(shard, directory):
    if platform.machine() != 'x86_64':
        raise ValueError('the schedule sweep requires x86-64')
    results = {}
    with TemporaryDirectory() as tmp:
        for label, sizes, features in batches(shard):
            builds = {}
            for name, flags in features.items():
                subprocess.run(['cargo', 'test', '--release', '--features', ','.join(flags),
                                '--lib', '--test', 'accuracy'], cwd=ROOT, check=True,
                               env=dict(os.environ, FFT_SIZES=','.join(map(str, sizes))))
                builds[name] = HARNESS, flags
            samples = []
            run_group(Path(tmp), builds, sizes, TRIALS, samples, [])
            results[label] = dict(sizes=sizes, features=features, samples=samples)
    doc = dict(shard=shard, trials=TRIALS, revision=command(['git', 'rev-parse', 'HEAD'], cwd=ROOT),
               cpu=command(['lscpu']), rustc=command(['rustc', '-vV']), results=results)
    directory.mkdir(parents=True, exist_ok=True)
    (directory / 'paired.json').write_text(json.dumps(doc, indent=2) + '\n')


def cases(doc):
    shard = doc['shard']
    if doc['trials'] != TRIALS or set(doc['results']) != {b[0] for b in batches(shard)}:
        raise ValueError('unexpected batches or trial count')
    cpu = next((line.partition(':')[2].strip() for line in doc['cpu'].splitlines()
                if line.startswith('Model name:')), 'unknown')
    for label, sizes, features in batches(shard):
        result = doc['results'][label]
        if result['sizes'] != sizes or result['features'] != features:
            raise ValueError('unexpected lengths or features')
        timings = reusable_trials(result['samples'], {k: dict(sizes=sizes) for k in features}, TRIALS)
        baseline, name = features
        comparison = f'four-{shard}' if name == 'four' else f"composite-{label.split('-')[0]}-{shard}"
        for n in sizes:
            h, w = shape(n)
            for p in ('f32', 'f64'):
                for direction in ('forward', 'inverse'):
                    keys = [(n, p, direction, i) for i in range(1, TRIALS + 1)]
                    old = [timings[(baseline, *k)] for k in keys]
                    new = [timings[(name, *k)] for k in keys]
                    ratios = [a / b for (a, _), (b, _) in zip(new, old)]
                    yield dict(shard=shard, cpu=cpu, batch=label, comparison=comparison, size=n, height=h, width=w,
                               precision=p, direction=direction, ratio=median(ratios),
                               drift=median(a / b for (_, a), (_, b) in zip(new, old)),
                               old_ref=median(m / r for m, r in old),
                               new_ref=median(m / r for m, r in new),
                               faster=sum(r < 1 for r in ratios), worst=max(ratios), best=min(ratios))


def families(row):
    h, w = row['height'], row['width']
    if not h:
        return ['controls']
    if row['comparison'].startswith('composite'):
        return ['all', 'radix 25' if w == 25 else 'large prime', f'height {h}']
    if row['precision'] == 'f64':
        return ['unchanged f64']
    return ['all', 'height < 4' if h < 4 else 'height 4-8' if h <= 8 else 'height > 8',
            'width > 16' if w > 16 else 'width <= 16',
            'both even' if h % 2 == w % 2 == 0 else 'odd dimension']


def summarize(rows):
    grouped = defaultdict(list)
    repeated = defaultdict(list)
    for row in rows:
        for family in families(row):
            grouped[row['comparison'], row['precision'], family].append(row)
        if row['height'] and row['comparison'].startswith('four') and row['precision'] == 'f32':
            repeated[row['size'], row['direction']].append(row)
    print('Each row compares a candidate with production on the same runner.\n')
    print('|Shard|Runner CPU|')
    print('|---:|---|')
    for shard, cpu in sorted({(r['shard'], r['cpu']) for r in rows}):
        print(f'|{shard}|{cpu}|')
    print()
    print('### SSE2 f32 across runners\n')
    print('|Cases|Faster median on all|Gained on all|Lost on any|>5% slower every trial on any|')
    print('|---:|---:|---:|---:|---:|')
    groups = repeated.values()
    faster = sum(all(r['ratio'] < 1 for r in g) for g in groups)
    gains = sum(all(r['new_ref'] < 1 <= r['old_ref'] for r in g) for g in groups)
    losses = sum(any(r['old_ref'] < 1 <= r['new_ref'] for r in g) for g in groups)
    regressions = sum(any(r['best'] > 1.05 for r in g) for g in groups)
    print(f'|{len(groups)}|{faster}|{gains}|{losses}|{regressions}|\n')
    print('### Results by runner and shape\n')
    print('|Comparison|Precision|Group|Cases|Wins before|Wins after|Gained|Lost|Time change|'
          'Faster every trial|Slower >5% every trial|Worst median|Reference drift|')
    print('|---|---|---|' + '---:|' * 10)
    for (backend, p, family), group in sorted(grouped.items()):
        before, after = [sum(r[k] < 1 for r in group) for k in ('old_ref', 'new_ref')]
        gained = sum(r['new_ref'] < 1 <= r['old_ref'] for r in group)
        lost = sum(r['old_ref'] < 1 <= r['new_ref'] for r in group)
        time, drift = [geometric_mean(r[k] for r in group) - 1 for k in ('ratio', 'drift')]
        faster = sum(r['faster'] == TRIALS for r in group)
        slower = sum(r['best'] > 1.05 for r in group)
        worst = max(r['ratio'] for r in group) - 1
        print(f'|{backend}|{p}|{family}|{len(group)}|{before}|{after}|{gained}|{lost}|{time:+.2%}|'
              f'{faster}|{slower}|{worst:+.2%}|{drift:+.2%}|')


def collect(directory, revision):
    rows, seen = [], set()
    for path in sorted(directory.glob('*/paired.json')):
        doc = json.loads(path.read_text())
        shard = doc['shard']
        if doc['revision'] != revision or shard in seen or shard not in range(SHARDS):
            raise ValueError(f'unexpected revision or duplicate/invalid shard in {path}')
        seen.add(shard)
        rows.extend(cases(doc))
    if len(seen) != SHARDS:
        raise ValueError('incomplete schedule sweep')
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--shard', type=int, choices=range(SHARDS))
    args = parser.parse_args()
    if args.shard is not None:
        measure_shard(args.shard, args.directory)
    else:
        data = collect(args.directory, command(['git', 'rev-parse', 'HEAD'], cwd=ROOT))
        with open('schedule-cases.csv', 'w', newline='') as file:
            writer = csv.DictWriter(file, fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)
        summarize(data)
