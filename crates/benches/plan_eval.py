"""Evaluate mixed-radix selectors on validated Plan Lab archives."""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import geometric_mean
import sys

import plan_lab

# Start with four-column work. Try small penalties for unused slots and
# live rows, with zero penalties first so ties keep the simpler model.
WEIGHTS = [(pad, live) for pad in (0, 2, 8) for live in (0, 2, 8)]


def score(row, weights):
    h, w = row['height'], row['width']
    rows, cols = (h + 3) // 4, (w + 3) // 4
    work = cols * h * row['factor_sum_h'] + rows * w * row['factor_sum_w']
    pad, live = weights
    return work + pad * (16 * rows * cols - h * w) + live * h * cols, h


def cases(directory):
    seen = set()
    for path in sorted(directory.rglob('lab-*.json')):
        doc = json.loads(path.read_text())
        if doc['run'] in seen:
            raise ValueError(f'duplicate run in {path}')
        seen.add(doc['run'])
        groups = {}
        for row in plan_lab.results(doc):
            key = tuple(row[k] for k in ('target', 'size', 'precision', 'direction'))
            if row['candidate'] == 'production' or row['candidate'].startswith('mixed-'):
                groups.setdefault(key, {})[row['candidate']] = row
        for group in groups.values():
            production = group.pop('production')
            if len(group) >= 2:
                yield production, list(group.values())


def evaluate(data, holdout):
    # Fit one shared set of weights on all OTHER lengths or CPU models.
    # Neither trial replicas nor compiler targets can cross that boundary.
    folds = {}
    for base, options in data:
        choices = [min(options, key=lambda r: score(r, weights)) for weights in WEIGHTS]
        folds.setdefault(base[holdout], []).append((base, options, choices))
    if not folds:
        raise ValueError('no lengths with competing mixed pairs')
    losses = {key: [math.fsum(math.log(c[i]['over_production']) for _, _, c in cases)
                    for i in range(len(WEIGHTS))] for key, cases in folds.items()}
    for key, group in folds.items():
        if len(folds) > 1:
            index = min(range(len(WEIGHTS)), key=lambda i: math.fsum(
                values[i] for other, values in losses.items() if other != key))
        for base, options, choices in group:
            best = min([base, *options], key=lambda r: r['over_production'])
            models = [('production', base, None), ('four-column', choices[0], WEIGHTS[0])]
            if len(folds) > 1:
                models.append(('held-out', choices[index], WEIGHTS[index]))
            for model, row, weights in models:
                yield {k: base[k] for k in ('run', 'revision', 'source', 'cpu', 'backend',
                       'target', 'size', 'precision', 'direction', 'trials')} | dict(
                    model=model, holdout=holdout, pad=weights[0] if weights else None,
                    live=weights[1] if weights else None, selected=row['candidate'],
                    best=best['candidate'], over_production=row['over_production'],
                    over_best=row['over_production'] / best['over_production'],
                    over_rustfft=row['over_rustfft'], faster=row['faster'],
                    reference_drift=row['reference_drift'])


def report(data, holdout, output):
    rows = list(evaluate(data, holdout))
    writer = csv.DictWriter(output, fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)
    print(len({r['size'] for r in rows}), 'lengths,', len({r['cpu'] for r in rows}),
          'CPU models', file=sys.stderr)
    for model in dict.fromkeys(r['model'] for r in rows):
        group = [r for r in rows if r['model'] == model]
        print(model, len(group), 'cases, geometric mean time vs production',
              f"{geometric_mean(r['over_production'] for r in group)-1:+.2%},",
              'vs best', f"{geometric_mean(r['over_best'] for r in group)-1:+.2%},",
              sum(r['over_production'] > 1.05 for r in group), '>5% slower than production,',
              sum(r['over_rustfft'] < 1 for r in group), 'wins vs RustFFT', file=sys.stderr)
    if len({r[holdout] for r in rows}) < 2:
        print(f'Skipping fit with only one distinct {holdout}', file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--holdout', choices=('size', 'cpu'), default='size')
    args = parser.parse_args()
    try:
        report(cases(args.directory), args.holdout, sys.stdout)
    except ValueError as error:
        parser.error(str(error))


if __name__ == '__main__':
    main()
