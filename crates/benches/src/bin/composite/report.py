"""Report the best observed shape for each case and retain the raw CSV."""
import csv
import sys
from collections import defaultdict
from statistics import geometric_mean, median


def compare(cases):
    """Compare like-for-like dimensions and track the power controls separately."""
    pairs = defaultdict(list)
    for (n, precision, _), choices in cases.items():
        family = 'power' if n & (n - 1) == 0 else 'other'
        original = [key for key in choices if key[0] in ('cooley-tukey', 'good-thomas')]
        if not original:
            raise ValueError(f'missing baseline for {n}')
        fastest = min(original, key=lambda k: median(x for x, _ in choices[k].values()))
        for (name, a, b), samples in choices.items():
            if name in ('thin8', 'block8'):
                reference = fastest
                method = name
            elif name.startswith(('batch-', 'blocked-', 'simd-')):
                method, algorithm = name.split('-', 1)
                reference = algorithm, a, b
            else:
                continue
            base = choices[reference]
            relative = median(x / base[t][0] for t, (x, _) in samples.items())
            rustfft = median(x / y for x, y in samples.values())
            pairs[family, precision, method].append((relative, rustfft))
    if not pairs:
        return
    print('\n| Lengths | Type | Method | Comparisons | Faster than baseline | Time / baseline | Time / RustFFT |')
    print('|---|---|---|---:|---:|---:|---:|')
    for (family, precision, method), values in sorted(pairs.items()):
        rel, rust = zip(*values)
        print(f'| {family} | {precision} | {method} | {len(rel)} | {sum(x < 1 for x in rel)} '
              f'| {geometric_mean(rel):.3f} | {geometric_mean(rust):.3f} |')
    print('\nBatch, blocked and simd use the same algorithm and factor order as the baseline. '
          'Power controls use the fastest original shape for each case. Ratios are geometric means.')


def report(rows):
    cases = defaultdict(lambda: defaultdict(dict))
    for row in rows:
        case = int(row['size']), row['precision'], row['direction']
        shape = row['algorithm'], int(row['first']), int(row['second'])
        trial = int(row['trial'])
        samples = cases[case][shape]
        if trial in samples:
            raise ValueError(f'duplicate trial for {case} {shape}')
        samples[trial] = float(row['monarch_ns']), float(row['rustfft_ns'])
    if not cases:
        raise ValueError('no measurements')
    trials = len(next(iter(next(iter(cases.values())).values())))
    wins = 0
    print('| N | Type | Direction | Fastest median | First × second | Time / RustFFT |')
    print('|---:|---|---|---|---|---:|')
    for case, choices in sorted(cases.items()):
        if any(set(values) != set(range(1, trials + 1)) for values in choices.values()):
            raise ValueError(f'incomplete trials for {case}')
        best = min(choices, key=lambda key: median(x for x, _ in choices[key].values()))
        ratio = median(x / y for x, y in choices[best].values())
        wins += ratio < 1
        n, precision, direction = case
        algorithm, first, second = best
        print(f'| {n} | {precision} | {direction} | {algorithm} | {first} × {second} | {ratio:.3f} |')
    print(f'\nBest observed candidates won {wins}/{len(cases)} cases over {trials} paired trials each.')

    compare(cases)


if __name__ == '__main__':
    with open(sys.argv[1], newline='') as source:
        report(csv.DictReader(source))
