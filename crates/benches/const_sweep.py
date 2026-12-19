"""Pair production and short-first schedules on every mixed-radix x86 case."""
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

from analyze_families import INTERLEAVED_SIZES, RADICES
from scorecard import reusable_trials
from sweep import HARNESS, ROOT, command, run_group

TARGETS = sorted(n for n in INTERLEAVED_SIZES if n & (n - 1))
CONTROLS = (32, 109, 191)
BACKENDS = ('sse2', 'avx', 'fma')
SHARDS = 7
TRIALS = 6


def batch(shard):
    # Spread large kernels across runners and repeat controls on every CPU.
    return sorted(TARGETS[shard::SHARDS] + list(CONTROLS))


def shape(n):
    return max((h, n // h) for h in RADICES if n % h == 0 and n // h in RADICES
               and n // h >= max(4, h))


def measure_shard(shard, directory):
    if platform.machine() != 'x86_64':
        raise ValueError('the schedule sweep requires x86-64')
    sizes = batch(shard)
    builds = {}
    for name in BACKENDS:
        backend = 'simd-audit-' + name
        features = [backend, 'planner-audit-const']
        subprocess.run(['cargo', 'test', '--release', '--features', ','.join(features),
                        '--lib', '--test', 'accuracy'], cwd=ROOT, check=True,
                       env=dict(os.environ, FFT_SIZES=','.join(map(str, sizes))))
        builds[name] = HARNESS, features
        builds['previous_' + name] = HARNESS, [backend]
    current, control = [], []
    with TemporaryDirectory() as tmp:
        run_group(Path(tmp), builds, sizes, TRIALS, current, control)
    doc = dict(shard=shard, sizes=sizes, trials=TRIALS, revision=command(['git', 'rev-parse', 'HEAD'], cwd=ROOT),
               cpu=command(['lscpu']), rustc=command(['rustc', '-vV']),
               features={k: f for k, (_, f) in builds.items()}, default=control, candidate=current)
    directory.mkdir(parents=True, exist_ok=True)
    (directory / 'paired.json').write_text(json.dumps(doc, indent=2) + '\n')


def cases(doc):
    sizes = batch(doc['shard'])
    if doc['sizes'] != sizes or doc['trials'] != TRIALS:
        raise ValueError('unexpected lengths or trial count')
    variants = {name: dict(sizes=sizes) for name in BACKENDS}
    old, new = [reusable_trials(doc[key], variants, TRIALS) for key in ('default', 'candidate')]
    for backend in BACKENDS:
        feature = 'simd-audit-' + backend
        if (doc['features']['previous_' + backend] != [feature] or
                doc['features'][backend] != [feature, 'planner-audit-const']):
            raise ValueError('backend mismatch')
        for n in sizes:
            h, w = (0, 0) if n in CONTROLS else shape(n)
            for p in ('f32', 'f64'):
                for direction in ('forward', 'inverse'):
                    keys = [(backend, n, p, direction, i) for i in range(1, TRIALS + 1)]
                    ratios = [new[k][0] / old[k][0] for k in keys]
                    yield dict(shard=doc['shard'], backend=backend, size=n, height=h, width=w,
                               precision=p, direction=direction, ratio=median(ratios),
                               drift=median(new[k][1] / old[k][1] for k in keys),
                               old_ref=median(old[k][0] / old[k][1] for k in keys),
                               new_ref=median(new[k][0] / new[k][1] for k in keys),
                               faster=sum(r < 1 for r in ratios), worst=max(ratios), best=min(ratios))


def families(row):
    h, w = row['height'], row['width']
    if not h:
        return ['controls']
    # Separate the original sample from unseen lengths when judging a rule.
    groups = ['all', 'pilot' if row['size'] in (24, 27, 36, 48, 54, 81, 108, 135, 162) else 'new']
    groups.append('short rows' if h < 4 else 'aligned' if h % 4 == w % 4 == 0 else 'partial')
    groups.append('width > 18' if w > 18 else 'width <= 18')
    groups.append('multiple of 3' if row['size'] % 3 == 0 else 'other radices')
    return groups


def summarize(rows):
    grouped = defaultdict(list)
    for row in rows:
        for family in families(row):
            grouped[row['backend'], row['precision'], family].append(row)
        if row['height']:
            grouped[row['backend'], 'both', 'all'].append(row)
            grouped['overall', 'both', 'all'].append(row)
    print('|Backend|Precision|Group|Cases|Wins before|Wins after|Gained|Lost|Time change|'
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
