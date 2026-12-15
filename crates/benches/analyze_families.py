#!/usr/bin/env python3
"""Summarize paired FFT audit trials by factorization and inferred default planner.

Planner labels mirror the default rules in src/lib.rs at the time this tool was
written; recheck them when those rules change. Ratios are medians of within-trial
ratios, not ratios of medians. Inputs may be planner_audit or paired_scan JSON.
"""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from statistics import median


def factors(n):
    result = []
    divisor = 2
    while divisor * divisor <= n:
        while n % divisor == 0:
            result.append(divisor)
            n //= divisor
        divisor += 1
    if n > 1:
        result.append(n)
    return result


# Mirror the combinations in interleaved::mixed. Orientation only affects
# scheduling, so the analysis needs the set of products, not the ranking.
INTERLEAVED_SIZES = {8, 16, 32, 64, 128} | {
    height * width
    for height in (3, 5, 6, 7, 9, 10, 11, 12)
    for width in (4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 15, 18, 20)
    if height * width <= 200
} | {height * 16 for height in (7, 10, 11, 12)} | {7 * 24}


def planner(n, precision, interleaved):
    # Mirrors FftPlan::algorithm with no audit features.
    if interleaved and n in INTERLEAVED_SIZES:
        return 'interleaved'
    fs = factors(n)
    prime = len(fs) == 1
    if n == 1:
        return 'identity'
    if n & (n - 1) == 0:
        return 'radix2'
    if precision == 'f64' and n >= 160 and prime and all(f <= 11 for f in factors(n - 1)):
        return 'rader'
    if n == 81:
        return 'radix9-square'
    if n >= 6 and n % 3 == 0 and (n // 3) & (n // 3 - 1) == 0 and n < 96:
        return 'radix3-power2'
    direct_odd = n * n <= n * sum(fs) + 32 * len(fs)
    if n == 9 and not direct_odd:
        return 'radix3-square'
    if n % 2 and (prime or direct_odd):
        return 'odd-butterfly'
    return 'composite'


def analyze(path):
    document = json.loads(path.read_text())
    results = document['results']
    trials = defaultdict(dict)
    backends = ('avx_backend', 'avx_fma', 'previous_avx_fma', 'batched', 'batched_avx_fma',
                'interleaved_base', 'interleaved', 'split_base', 'split_fma')
    for row in results:
        impl = row['implementation']
        if impl not in ('candidate', 'rustfft', 'rustfft_sse', 'rustfft_scalar', *backends):
            continue
        key = (row['size'], row['precision'], row['direction'], row['trial'])
        value = row['ns_per_transform']
        if value <= 0 or impl in trials[key]:
            raise ValueError(f'invalid or duplicate {impl}: {key}')
        trials[key][impl] = value
    expected_trials = document['metadata']['trials']
    expected = {(n, p, d, t) for n in document['metadata']['sizes']
                for p in ('f32', 'f64') for d in ('forward', 'inverse')
                for t in range(1, expected_trials + 1)}
    if set(trials) != expected:
        raise ValueError('missing or unexpected size/precision/direction/trial combinations')
    ratios = defaultdict(lambda: defaultdict(list))
    variants = document['metadata'].get('variants', {})
    # Archived sweeps measured interleaving as an opt-in variant.
    simd = document['metadata'].get('machine') in ('arm64', 'aarch64', 'x86_64', 'AMD64')
    interleaved = simd and 'interleaved_base' not in variants and 'interleaved' not in variants
    backend_sizes = {name: set(variants.get(name, {}).get('sizes', []))
                     for name in backends}
    for backend in document['metadata'].get('rustfft_backend_probes', []):
        backend_sizes['rustfft_' + backend] = set(document['metadata']['rustfft_backend_probe_sizes'])
    for (size, precision, direction, _), values in trials.items():
        for name, sizes in backend_sizes.items():
            if size in sizes and name not in values:
                raise ValueError(f'missing {name} trial: {size} {precision} {direction}')
        if 'candidate' not in values or 'rustfft' not in values:
            raise ValueError(f'missing candidate or RustFFT trial: {size} {precision} {direction}')
        key = (size, precision, direction)
        for name, numerator, denominator in (
            ('candidate_over_auto', 'candidate', 'rustfft'),
            ('avx_over_candidate', 'avx_backend', 'candidate'),
            ('avx_over_auto', 'avx_backend', 'rustfft'),
            ('fma_over_avx', 'avx_fma', 'avx_backend'),
            ('fma_over_previous_fma', 'avx_fma', 'previous_avx_fma'),
            ('fma_over_candidate', 'avx_fma', 'candidate'),
            ('fma_over_auto', 'avx_fma', 'rustfft'),
            ('batched_over_candidate', 'batched', 'candidate'),
            ('batched_fma_over_fma', 'batched_avx_fma', 'avx_fma'),
            ('batched_fma_over_batched', 'batched_avx_fma', 'batched'),
            ('batched_fma_over_auto', 'batched_avx_fma', 'rustfft'),
            ('candidate_over_split', 'candidate', 'split_base'),
            ('fma_over_split', 'avx_fma', 'split_fma'),
            ('split_base_over_auto', 'split_base', 'rustfft'),
            ('split_fma_over_auto', 'split_fma', 'rustfft'),
            ('interleaved_over_candidate', 'interleaved', 'candidate'),
            ('interleaved_over_fma', 'interleaved', 'avx_fma'),
            ('interleaved_over_base', 'interleaved', 'interleaved_base'),
            ('interleaved_base_over_auto', 'interleaved_base', 'rustfft'),
            ('interleaved_over_auto', 'interleaved', 'rustfft'),
            ('candidate_over_sse', 'candidate', 'rustfft_sse'),
            ('candidate_over_scalar', 'candidate', 'rustfft_scalar'),
            ('sse_over_auto', 'rustfft_sse', 'rustfft'),
            ('scalar_over_auto', 'rustfft_scalar', 'rustfft'),
        ):
            if numerator in values and denominator in values:
                ratios[key][name].append(values[numerator] / values[denominator])
    rows = []
    for (size, precision, direction), metrics in sorted(ratios.items()):
        if len(metrics['candidate_over_auto']) != expected_trials:
            raise ValueError(f'incomplete trials: {size} {precision} {direction}')
        for name, values in metrics.items():
            if len(values) != expected_trials:
                raise ValueError(f'incomplete {name} trials: {size} {precision} {direction}')
        fs = factors(size)
        power2 = 1
        for factor in fs:
            if factor == 2:
                power2 *= 2
        rows.append({'size': size, 'precision': precision, 'direction': direction,
                     'planner_inferred': planner(size, precision, interleaved),
                     'factors': '*'.join(map(str, fs)) or '1',
                     'power_of_two_factor': power2,
                     **{name: median(values) for name, values in metrics.items()}})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--csv', type=Path, required=True)
    args = parser.parse_args()
    rows = analyze(args.input)
    machine = json.loads(args.input.read_text())['metadata'].get('machine', '')
    if not rows:
        raise ValueError('no measurements')
    fields = ['size', 'precision', 'direction', 'planner_inferred', 'factors',
              'power_of_two_factor', 'candidate_over_auto', 'candidate_over_sse',
              'candidate_over_scalar', 'sse_over_auto', 'scalar_over_auto',
              'avx_over_candidate', 'avx_over_auto', 'fma_over_avx',
              'fma_over_candidate', 'fma_over_auto', 'fma_over_previous_fma',
              'batched_over_candidate', 'batched_fma_over_fma', 'batched_fma_over_batched',
              'batched_fma_over_auto',
              'candidate_over_split', 'fma_over_split', 'split_base_over_auto', 'split_fma_over_auto',
              'interleaved_over_candidate',
              'interleaved_over_fma', 'interleaved_over_base', 'interleaved_base_over_auto',
              'interleaved_over_auto']
    args.csv.parent.mkdir(parents=True, exist_ok=True)
    with args.csv.open('w', newline='') as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    if machine not in ('x86_64', 'AMD64') and any(
            'fma_over_auto' in r or 'batched_fma_over_auto' in r for r in rows):
        print('AVX is inactive on this architecture. These are control measurements.')
    batched = [r for r in rows if 'batched_fma_over_fma' in r and 'batched_fma_over_batched' in r]
    if batched:
        print('Median paired time ratios below 1 favor the numerator. FMA denotes AVX+FMA.')
        print('size precision direction batch/default batch+FMA/FMA batch+FMA/batch batch+FMA/RustFFT')
        for row in batched:
            print(f"{row['size']:4} {row['precision']:9} {row['direction']:9} "
                  f"{row['batched_over_candidate']:13.3f} {row['batched_fma_over_fma']:13.3f} "
                  f"{row['batched_fma_over_batched']:15.3f} {row['batched_fma_over_auto']:17.3f}")
        print()
    split = [r for r in rows if 'candidate_over_split' in r and r['planner_inferred'] == 'interleaved']
    if split:
        print('Default planner / split control on the same backend. Below 1 favors interleaving.')
        print('size precision direction base/split     FMA/split')
        for row in split:
            fma = f"{row['fma_over_split']:.3f}" if 'fma_over_split' in row else '-'
            print(f"{row['size']:4} {row['precision']:9} {row['direction']:9} "
                  f"{row['candidate_over_split']:10.3f} {fma:>13}")
        print()
    interleaved = [r for r in rows if 'interleaved_over_auto' in r]
    if interleaved:
        print('By-value timings. RustFFT includes the copy before the in-place FFT.')
        print('build              wins/cases    median/RustFFT   cases 2x slower or worse')
        for build in ('candidate', 'fma', 'interleaved_base', 'interleaved'):
            metric = build + '_over_auto'
            times = [row[metric] for row in interleaved if metric in row]
            if times:
                print(f'{build:18} {sum(t < 1 for t in times):4}/{len(times):<5} '
                      f'{median(times):16.3f} {sum(t >= 2 for t in times):8}')
        controls = ['candidate', 'fma', 'base', 'auto']
        controls = [k for k in controls if any('interleaved_over_' + k in r for r in interleaved)]
        print('New uses interleaved AVX+FMA on supported x86 targets. Base uses the default SIMD backend.')
        print('size precision direction', *(f"{'new/' + k:>13}" for k in controls))
        for row in interleaved:
            ratios = [row.get('interleaved_over_' + name) for name in controls]
            print(f"{row['size']:4} {row['precision']:9} {row['direction']:9}",
                  *(f'{v:13.3f}' if v is not None else '            -' for v in ratios))
        print()
    comparison = [r for r in rows if 'fma_over_previous_fma' in r]
    if comparison:
        print('Median paired time ratios below 1 favor the new AVX+FMA build.')
        print('size precision direction new/previous new/SSE2 new/RustFFT')
        for row in comparison:
            print(f"{row['size']:4} {row['precision']:9} {row['direction']:9} "
                  f"{row['fma_over_previous_fma']:12.3f} {row['fma_over_candidate']:8.3f} "
                  f"{row['fma_over_auto']:11.3f}")
        print()
    print('Ratios are median paired trial ratios. Planner labels are inferred from default rules.')
    print('planner cases median_monarch/auto cases_2x+ cases_3x+')
    for group in sorted({r['planner_inferred'] for r in rows}):
        selected = [r for r in rows if r['planner_inferred'] == group]
        values = [r['candidate_over_auto'] for r in selected]
        print(f'{group:18} {len(values):4} {median(values):10.3f} '
              f'{sum(v >= 2 for v in values):9} {sum(v >= 3 for v in values):9}')
    print('\nWorst cases: size precision direction planner factors monarch/auto monarch/sse')
    for row in sorted(rows, key=lambda r: r['candidate_over_auto'], reverse=True)[:20]:
        sse = row.get('candidate_over_sse')
        print(f"{row['size']:4} {row['precision']:9} {row['direction']:9} "
              f"{row['planner_inferred']:18} {row['factors']:14} "
              f"{row['candidate_over_auto']:8.3f} {sse if sse is not None else '-'}")
    avx_rows = [r for r in rows if 'avx_over_candidate' in r]
    if avx_rows:
        if machine not in ('x86_64', 'AMD64'):
            print('\nThe AVX feature is inactive on this architecture; these are control measurements.')
        print('\nExperimental backend/default by inferred planner (below 1 favors experimental):')
        for group in sorted({r['planner_inferred'] for r in avx_rows}):
            values = [r['avx_over_candidate'] for r in avx_rows if r['planner_inferred'] == group]
            print(f'{group:18} {len(values):4} median {median(values):.3f} '
                  f'8%+ faster {sum(v < 0.92 for v in values):3} '
                  f'8%+ slower {sum(v > 1.08 for v in values):3}')
        print('\nLargest experimental-backend regressions:')
        for row in sorted(avx_rows, key=lambda r: r['avx_over_candidate'], reverse=True)[:20]:
            print(f"{row['size']:4} {row['precision']:9} {row['direction']:9} "
                  f"{row['planner_inferred']:18} {row['avx_over_candidate']:.3f}")
    fma_rows = [r for r in rows if 'fma_over_avx' in r]
    if fma_rows:
        print('\nFMA/AVX by inferred planner (below 1 favors FMA):')
        for group in sorted({r['planner_inferred'] for r in fma_rows}):
            values = [r['fma_over_avx'] for r in fma_rows if r['planner_inferred'] == group]
            print(f'{group:18} {len(values):4} median {median(values):.3f} '
                  f'8%+ faster {sum(v < 0.92 for v in values):3} '
                  f'8%+ slower {sum(v > 1.08 for v in values):3}')
    print(f'\nSaved {len(rows)} cases to {args.csv}')


if __name__ == '__main__':
    main()
