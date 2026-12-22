"""Evaluate complete focused FFT plans, including the production fallback."""
import argparse
from collections import defaultdict
import csv
import json
from math import log2
from pathlib import Path
from statistics import geometric_mean, median

from analyze_families import planner
from scorecard import reusable_trials


def cases(document, cpu, backend):
    variants, trials = document['variants'], document['trials']
    sizes = variants['default']['sizes']
    if not sizes or len(set(sizes)) != len(sizes) or trials < 2 or any(v['sizes'] != sizes for v in variants.values()):
        raise ValueError('expected paired candidates over identical lengths')
    refs = document['references']
    # Archived focused jobs only recorded automatic planning.
    reference = 'sse' if backend == 'SSE2' and 'sse' in refs else 'auto'
    times = reusable_trials(refs[reference], variants, trials)
    for n in sizes:
        for p in ('f32', 'f64'):
            for d in ('forward', 'inverse'):
                costs, references, drift = {}, {}, {}
                base = [times['default', n, p, d, i] for i in range(1, trials + 1)]
                for name in variants:
                    pairs = [times[name, n, p, d, i] for i in range(1, trials + 1)]
                    costs[name] = median(a / b for (a, _), (b, _) in zip(pairs, base))
                    references[name] = median(a / b for a, b in pairs)
                    drift[name] = median(a / b for (_, a), (_, b) in zip(pairs, base))
                yield dict(cpu=cpu, size=n, precision=p, direction=d,
                           family=planner(n, p, True, backend, d),
                           costs=costs, references=references, drift=drift)


def convolution_work(n):
    m = next(m for m in (256, 320, 384, 448, 480) if m >= 2 * n - 1)
    return m * log2(m) / (n * n)


def predict(case, peers, cross_cpu, scale=False):
    # Estimate relative end-to-end cost per production family and precision.
    # Both directions of the test length stay out, including replicas.
    training = defaultdict(list)
    for other in peers:
        if other['size'] == case['size'] or (cross_cpu and other['cpu'] == case['cpu']):
            continue
        training[other['size']].append(other['costs'])
    if len(training) < 2:
        return 'default'
    # A repeated CPU job must not give one length extra weight.
    def cost(name):
        # Only scale when the baseline really is the direct prime DFT.
        # Rader and packed Rader have different cost curves.
        if scale and name != 'default' and case['family'] == 'odd-butterfly':
            return convolution_work(case['size']) * geometric_mean(
                median(c[name] for c in replicas) / convolution_work(n)
                for n, replicas in training.items())
        return geometric_mean(median(c[name] for c in replicas) for replicas in training.values())
    pick = min(case['costs'], key=cost)
    return pick if cost(pick) < 0.97 else 'default'


def evaluate(data, training=None):
    groups = defaultdict(list)
    if training is None:
        training = data
    elif max(r['size'] for r in training) >= min(r['size'] for r in data):
        raise ValueError('extrapolation requires disjoint training and test ranges')
    for case in training:
        groups[case['family'], case['precision'], case['direction']].append(case)
    multiple = len({r['cpu'] for r in data}) > 1
    for case in data:
        peers = groups[case['family'], case['precision'], case['direction']]
        costs, refs = case['costs'], case['references']
        best = min(costs, key=costs.get)
        picks = {'production': 'default', 'best observed': best,
                 'held-out length': predict(case, peers, False)}
        if {'natural', 'tiled', 'reversed'} <= costs.keys():
            picks['scaled length'] = predict(case, peers, False, scale=True)
            if multiple:
                picks['scaled length + CPU'] = predict(case, peers, True, scale=True)
        if 'cost' in costs:
            picks['compile-time cost'] = 'cost'
        if multiple:
            picks['held-out length + CPU'] = predict(case, peers, True)
        for model, name in picks.items():
            yield {key: case[key] for key in ('cpu', 'size', 'precision', 'direction', 'family')} | dict(
                model=model, selected=name, best=best, over_production=costs[name],
                over_best=costs[name] / costs[best], over_rustfft=refs[name],
                reference_drift=case['drift'][name], any_win=min(refs.values()) < 1)


def report(study, data, writer, training=None):
    rows = list(evaluate(data, training))
    for row in rows:
        writer.writerow(dict(study=study, **row))
    for model in dict.fromkeys(r['model'] for r in rows):
        group = [r for r in rows if r['model'] == model]
        def change(key):
            return f"{geometric_mean(r[key] for r in group)-1:+.2%}"
        print(f"| {study} | {len({r['cpu'] for r in group})} | {model} | {len(group)} "
              f"| {sum(r['selected'] != 'default' for r in group)} | {change('over_production')} "
              f"| {change('over_best')} | {sum(r['over_production'] > 1.05 for r in group)} "
              f"| {sum(r['over_rustfft'] < 1 for r in group)} | {sum(r['any_win'] for r in group)} |")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--csv', type=Path, required=True)
    args = parser.parse_args()
    studies = defaultdict(list)
    future = defaultdict(list)
    specs = {}
    sse_references = set()
    for path in sorted(args.directory.glob('quick-*/quick.json')):
        study = path.parent.name.removeprefix('quick-').removesuffix('-2')
        parts = study.split('-', 2)
        if len(parts) != 3:
            continue
        _, mode, backend = parts
        if mode not in ('schedule', 'convolution', 'tiles', 'strip'):
            continue
        label = {'neon': 'NEON — Linux ARM', 'avx': 'AVX', 'sse2': 'SSE2', 'fma': 'AVX+FMA'}[backend]
        cpu = next((line.partition(':')[2].strip() for line in path.with_name('cpu.txt').read_text().splitlines()
                    if line.startswith('Model name:')), '')
        doc = json.loads(path.read_text())
        if backend == 'sse2':
            sse_references.add('SSE4.1' if 'sse' in doc['references'] else 'automatic')
            if len(sse_references) > 1:
                raise ValueError('mixed SSE reference planners in focused jobs')
        config = doc['machine'], doc['variants'], doc['trials']
        if not cpu or specs.setdefault(study, config) != config:
            raise ValueError(f'{path}: missing CPU or inconsistent variants')
        studies[study].extend(cases(doc, cpu, label))
        unseen = path.with_name('quick-future.json')
        if mode == 'tiles' and unseen.exists():
            test = json.loads(unseen.read_text())
            expected = {name: sorted(v['features'] + ['planner-audit-extended']) for name, v in doc['variants'].items()}
            if (test['references'].keys() != doc['references'].keys() or
                    test['machine'] != doc['machine'] or
                    {name: sorted(v['features']) for name, v in test['variants'].items()} != expected):
                raise ValueError(f'{unseen}: incompatible extrapolation candidates')
            future[study].extend(cases(test, cpu, label))
    if not studies:
        parser.error('no focused schedule, convolution or tiles artifacts')
    print('## Focused plan headroom\n')
    if sse_references:
        print(f'Monarch SSE2 uses the RustFFT {next(iter(sse_references))} reference.\n')
    print('| Study | CPUs | Selection | Cases | Nondefault build | Time vs production | Time vs best | >5% slower vs production | Wins | Any variant wins |')
    print('|---|---:|---|---:|---:|---:|---:|---:|---:|---:|')
    with args.csv.open('w', newline='') as out:
        fields = ['study', *next(evaluate(next(iter(studies.values()))))]
        writer = csv.DictWriter(out, fieldnames=fields)
        writer.writeheader()
        for study, data in studies.items():
            report(study, data, writer)
            if study in future:
                report(study + ' above 200', future[study], writer, training=data)
    print('\nCases include replicas. Best observed minimizes paired Monarch time. '
          'Any variant wins counts cases where at least one build beats its own RustFFT reference. '
          'CPU holdout requires distinct models. Rows above 200 train only on the original sample. '
          'Time changes are geometric means.')


if __name__ == '__main__':
    main()
