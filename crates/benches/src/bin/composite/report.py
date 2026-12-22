"""Report the best observed shape for each case and retain the raw CSV."""
import csv
import sys
from collections import defaultdict
from statistics import median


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


if __name__ == '__main__':
    with open(sys.argv[1], newline='') as source:
        report(csv.DictReader(source))
