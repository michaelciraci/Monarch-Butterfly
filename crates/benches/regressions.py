#!/usr/bin/env python3
"""Compare two Monarch revisions using reusable buffers on the same runners."""
import argparse
import csv
import inspect
import json
import subprocess
from pathlib import Path
from runpy import run_path
from statistics import geometric_mean, median

from scorecard import CASES, PRIMARY, check_revision_build, reusable_trials, runner


# Flags added after RUSTFLAGS to select each x86 backend. AVX+FMA keeps the
# caller's target, normally native.
IMPLEMENTATIONS = {'candidate': '-C target-cpu=x86-64',
                   'avx_backend': '-C target-cpu=x86-64 -C target-feature=+avx',
                   'avx_fma': ''}


def command(args, **kwargs):
    return subprocess.check_output(args, text=True, **kwargs).strip()


def backend_flags(backend, flags, target=None):
    """Return the full compiler flags after checking that they select this backend."""
    flags = f'{flags} {IMPLEMENTATIONS[backend]}'.strip()
    args = ['--target', target] if target else []
    cfg = command(['rustc', *args, *flags.split(), '--print', 'cfg']).splitlines()
    actual = tuple(f'target_feature="{name}"' in cfg for name in ('avx', 'fma'))
    expected = {'candidate': (False, False), 'avx_backend': (True, False), 'avx_fma': (True, True)}[backend]
    if 'target_arch="x86_64"' not in cfg or actual != expected:
        raise ValueError(f'compiler flags {flags!r} do not select {backend}')
    return flags


def sizes_from_spec(spec, *, limit=200):
    sizes = set()
    for item in spec.split(','):
        first, _, last = item.partition('-')
        low, high = int(first), int(last or first)
        if not 1 <= low <= high <= limit or item.endswith('-'):
            raise ValueError(f'invalid length or range: {item}')
        sizes.update(range(low, high + 1))
    return sorted(sizes)


def plans(source):
    module = run_path(str(source / 'crates/benches/analyze_families.py'))
    planner = module['planner']
    # Older revisions only accepted the three architecture-independent arguments.
    accepts_backend = 'backend' in inspect.signature(planner).parameters

    def family(n, precision, backend):
        if accepts_backend:
            return planner(n, precision, interleaved=True, backend=backend)
        return planner(n, precision, interleaved=True)

    backends = (None, *PRIMARY['x86'].values(), *PRIMARY['linux-arm'].values(), *PRIMARY['apple'].values())
    return {n: tuple(family(n, p, backend) for backend in backends
                     for p in ('f32', 'f64')) for n in range(1, 201)}


def comparison_metadata(source, previous):
    current, baseline = plans(source), plans(previous)
    revision = command(['git', 'rev-parse', 'HEAD'], cwd=previous)
    # Include kernel edits declared on any commit in the push, even when a
    # later commit only updates the benchmark harness.
    trailers = command(['git', 'log', '--format=%(trailers:key=FFT-Sizes,valueonly,separator=%x2C)',
                        f'{revision}..HEAD'], cwd=source)
    declared = {n for line in trailers.splitlines() if line.strip() for n in sizes_from_spec(line)}
    return {
        'revision': revision,
        'dirty_checkout': bool(command(['git', 'status', '--porcelain'], cwd=previous)),
        'plan_changes': [n for n in current if current[n] != baseline[n]],
        'declared_sizes': sorted(declared),
    }


def paired_cases(document, revision, baseline):
    meta = document['metadata']
    old = meta['regression']
    if (meta['revision'] != revision or old['revision'] != baseline
            or meta['dirty_checkout'] or old['dirty_checkout']):
        raise ValueError(f'expected clean checkouts of {revision} and {baseline}')
    if meta.get('reusable_reference') != 'process_immutable_with_scratch':
        raise ValueError('expected reusable-buffer measurements')
    trials = meta['trials']
    if trials < 2:
        raise ValueError('repeat trials are required')
    host = runner(meta)
    backends = {name: label for name, label in PRIMARY[host].items() if name in meta['variants']}
    if not backends:
        raise ValueError('no production backends measured')
    variants = {name: {'flags': IMPLEMENTATIONS[name] if host == 'x86' else '', 'sizes': meta['sizes']}
                for name in backends}
    for name, expected in variants.items():
        if meta['variants'].get(name) != expected:
            raise ValueError(f'unexpected flags or lengths for {name}')
    current = reusable_trials(document['reusable'], meta['variants'], trials)
    previous = reusable_trials(document['previous_reusable'], variants, trials)
    for name, label in backends.items():
        for size in meta['sizes']:
            for precision in ('f32', 'f64'):
                for direction in ('forward', 'inverse'):
                    keys = [(name, size, precision, direction, t) for t in range(1, trials + 1)]
                    now = [current[k][0] for k in keys]
                    before = [previous[k][0] for k in keys]
                    ratios = [a / b for a, b in zip(now, before)]
                    yield dict(backend=label, size=size, precision=precision, direction=direction,
                               current_ns=median(now), previous_ns=median(before),
                               ratio=median(ratios), over_5=sum(r > 1.05 for r in ratios),
                               over_10=sum(r > 1.10 for r in ratios),
                               **{f'trial_{i}_ratio': r for i, r in enumerate(ratios, 1)})


def collect(directory, revision, baseline, extra_sizes=()):
    if revision == baseline:
        raise ValueError('expected two different commits')
    rows = {}
    settings = None
    for path in sorted(directory.glob('*/results.json')):
        document = json.loads(path.read_text())
        meta = document['metadata']
        check_revision_build(meta)
        old = meta['regression']
        config = (old['plan_changes'], old['declared_sizes'], meta['trials'], meta['rounds'],
                  meta['budget_ms'], meta['harness_lock_sha256'], meta['rustflags'])
        if settings is not None and config != settings:
            raise ValueError(f'{path}: inconsistent benchmark settings or length groups')
        settings = config
        for row in paired_cases(document, revision, baseline):
            case = row['size'], row['precision'], row['direction']
            cases = rows.setdefault(row['backend'], {})
            if case in cases:
                raise ValueError(f"{path}: duplicate {row['backend']} case {case}")
            cases[case] = row
    if not rows:
        raise ValueError('no sweep results found')
    for label, cases in rows.items():
        if cases.keys() != CASES:
            raise ValueError(f'{label}: expected all {len(CASES)} cases')
    changed, declared, trials = settings[:3]
    affected = set(changed) | set(declared) | set(extra_sizes)
    for cases in rows.values():
        for row in cases.values():
            row['targeted'] = row['size'] in affected
    return rows, affected, trials


def summarize(cases, trials):
    cases = list(cases)
    return dict(cases=len(cases),
                time_ratio=geometric_mean(r['ratio'] for r in cases) if cases else None,
                over_5=sum(r['ratio'] > 1.05 for r in cases),
                over_10=sum(r['ratio'] > 1.10 for r in cases),
                all_over_5=sum(r['over_5'] == trials for r in cases),
                all_over_10=sum(r['over_10'] == trials for r in cases))


def change(ratio):
    return '—' if ratio is None else f'{ratio - 1:+.2%}'


def write_csv(path, rows):
    with path.open('w', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def report(directory, revision, baseline, rows, affected, trials):
    print(f'## Monarch reusable buffers — `{revision[:7]}` vs `{baseline[:7]}`\n')
    print('Negative time changes are faster. Each case uses the median of paired trial ratios. '
          'Each backend uses the geometric mean across cases.\n')
    print('Targeted lengths include inferred planner changes and declared kernel changes. '
          'Other lengths can still share code with them.\n')
    print(f'Targeted lengths ({len(affected)}) — ' + (', '.join(map(str, sorted(affected))) or 'none identified') + '\n')
    print('| Backend | All cases | Other lengths | >5% slower | >10% slower | Every trial >5% | Every trial >10% |')
    print('|---|---:|---:|---:|---:|---:|---:|')
    summary = []
    groups = [(label, list(rows[label].values())) for builds in PRIMARY.values()
              for label in builds.values() if label in rows]
    details = [dict(revision=revision, baseline=baseline, **r) for _, cases in groups for r in cases]
    for label, cases in groups + [('Combined', details)]:
        total = summarize(cases, trials)
        other = summarize((r for r in cases if not r['targeted']), trials)
        print(f"| {label} | {change(total['time_ratio'])} | {change(other['time_ratio'])} "
              f"| {total['over_5']} | {total['over_10']} | {total['all_over_5']} | {total['all_over_10']} |")
        for group, stats in [('all', total), ('other', other)]:
            summary.append(dict(revision=revision, baseline=baseline, backend=label, group=group, **stats))
    print(f'\nCounts cover all cases. Each >10% count is included in >5%. '
          f'Every trial means all {trials} trials exceeded the threshold.\n')
    details.sort(key=lambda r: (r['over_10'] == trials, r['over_5'] == trials, r['ratio']), reverse=True)
    write_csv(directory / 'regressions.csv', summary)
    write_csv(directory / 'regression-cases.csv', details)
    flags = [r for r in details if r['ratio'] > 1.05]
    print(f'### Cases over 5% slower ({len(flags)})\n')
    print('The table shows up to 30 cases, with repeated slowdowns first. '
          'See `regression-cases.csv` for all cases and trial ratios.\n')
    if flags:
        print('| Backend | N | Type | Direction | Targeted | Previous ns | Current ns | Change | Trials >5% | Trials >10% |')
        print('|---|---:|---|---|---|---:|---:|---:|---:|---:|')
        for r in flags[:30]:
            print(f"| {r['backend']} | {r['size']} | {r['precision']} | {r['direction']} "
                  f"| {'yes' if r['targeted'] else 'no'} | {r['previous_ns']:.2f} | {r['current_ns']:.2f} "
                  f"| {change(r['ratio'])} | {r['over_5']}/{trials} | {r['over_10']}/{trials} |")
        print()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--revision', required=True)
    parser.add_argument('--baseline', required=True)
    parser.add_argument('--affected-sizes', help='additional targeted lengths or ranges, e.g. 27,54,80-82')
    parser.add_argument('--output', type=Path, default=Path('.'))
    args = parser.parse_args()
    extra = sizes_from_spec(args.affected_sizes) if args.affected_sizes else []
    results = collect(args.directory, args.revision, args.baseline, extra)
    args.output.mkdir(parents=True, exist_ok=True)
    report(args.output, args.revision, args.baseline, *results)
