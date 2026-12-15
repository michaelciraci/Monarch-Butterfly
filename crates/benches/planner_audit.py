#!/usr/bin/env python3
"""Compare available planner alternatives on one host and a range of FFT sizes."""

import argparse
from contextlib import redirect_stdout
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from analyze_families import INTERLEAVED_SIZES
from paired_scan import HARNESS, command, measure, prepare
from scan import sizes_from_spec

TWIDDLED = 'monarch-butterfly/planner-audit-twiddled'


def prime(n):
    return n >= 2 and all(n % d for d in range(2, int(n ** 0.5) + 1))


def rader(n):
    if n < 17 or not prime(n):
        return False
    rest = n - 1
    for factor in (2, 3, 5, 7, 11):
        while rest % factor == 0:
            rest //= factor
    return rest == 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    baseline = parser.add_mutually_exclusive_group()
    baseline.add_argument('--avx-fma-baseline', type=Path,
                          help='also measure AVX+FMA from this checkout alongside --variant avx_fma')
    baseline.add_argument('--regression-baseline', type=Path,
                          help='pair reusable timings with the same backends from this checkout')
    baseline.add_argument('--twiddled-control', action='store_true',
                          help='pair each backend with its regular twiddled three-row layout')
    parser.add_argument('--sizes', help='FFT lengths, ranges, or focused for interleaved plans '
                        'and a fallback (default: 1-200)')
    parser.add_argument('--trials', type=int, default=3)
    parser.add_argument('--rounds', type=int, default=3)
    parser.add_argument('--budget-ms', type=int, default=3)
    parser.add_argument('--single-binary', action='store_true',
                        help='compile all lengths specified by --sizes together for each implementation')
    parser.add_argument('--save-binaries', type=Path,
                        help='save the measured single-binary builds for disassembly')
    parser.add_argument('--stability', action='store_true',
                        help='diagnose timing variability at 8 and 64 after the focused AVX audit')
    parser.add_argument('--reusable', action='store_true',
                        help='also compare reusable buffers with immutable RustFFT in each scan binary')
    parser.add_argument('--probe-rustfft-backends', action='store_true',
                        help='also time RustFFT scalar and SSE where available')
    parser.add_argument('--verify-only', action='store_true', help='verify all selected variants without timing')
    parser.add_argument('--variant', action='append', help='only measure this named alternative; may be repeated')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if min(args.trials, args.rounds, args.budget_ms) < 1:
        parser.error('trials, rounds, and budget must be positive')
    if args.reusable and args.verify_only:
        parser.error('--reusable requires a timed scan')
    if args.regression_baseline and not args.reusable:
        parser.error('--regression-baseline requires --reusable')
    if args.twiddled_control and not (args.reusable and args.single_binary):
        parser.error('--twiddled-control requires --single-binary and --reusable')
    if args.twiddled_control and args.probe_rustfft_backends:
        parser.error('--twiddled-control only measures the reusable workload')
    if (args.regression_baseline or args.twiddled_control) and args.trials < 2:
        parser.error('paired comparisons require at least two trials')
    if not args.verify_only and args.output is None:
        parser.error('--output is required unless --verify-only is set')
    if args.single_binary and args.sizes is None:
        parser.error('--single-binary requires --sizes')
    if args.save_binaries and (not args.single_binary or args.verify_only):
        parser.error('--save-binaries requires a timed --single-binary run')
    if args.sizes == 'focused':
        sizes = sorted(INTERLEAVED_SIZES | {17})
    else:
        sizes = sizes_from_spec(args.sizes if args.sizes is not None else '1-200')
    source = args.source.resolve()
    env = os.environ.copy()
    env.setdefault('RUSTFLAGS', '-C target-cpu=native')
    env.pop('CARGO_TARGET_DIR', None)
    if args.verify_only:
        # Verification does not report timings; faster builds make a full sweep practical.
        env['CARGO_PROFILE_RELEASE_OPT_LEVEL'] = '0'
        # Use the compact debug schedules when LLVM cannot eliminate unused tiles.
        env['CARGO_PROFILE_RELEASE_DEBUG_ASSERTIONS'] = 'true'

    batched_sizes = [n for n in sizes if n in (8, 32, 36, 64, 72, 128, 144)]
    batched_fma = 'planner-audit-batched,simd-audit-fma'
    split = 'monarch-butterfly/planner-audit-split'
    variants = {
        'candidate': (None, sizes),
        'rader': ('experimental-rader', [n for n in sizes if rader(n)]),
        'direct': ('force-direct-primes', [n for n in sizes if n >= 160 and rader(n)]),
        'batched': ('planner-audit-batched', batched_sizes),
        'batched_avx_fma': (batched_fma, batched_sizes),
        'split_base': (split, sizes),
        'split_fma': ('simd-audit-fma,' + split, sizes),
        'base12': ('planner-audit-base12', [n for n in sizes if n in (12, 72, 84, 96, 144, 192)]),
        'shared_radix3': ('planner-audit-shared-radix3', [n for n in sizes if n in (6, 12, 24, 48)]),
        'avx_backend': ('simd-audit-avx', sizes),
        'avx_fma': ('simd-audit-fma', sizes),
    }
    defaults = () if args.twiddled_control else ('rader', 'direct')
    requested = set(args.variant or defaults)
    if args.twiddled_control and requested - {'avx_backend', 'avx_fma'}:
        parser.error('--twiddled-control supports only the default, avx_backend and avx_fma builds')
    if args.stability and (args.verify_only or not args.single_binary or not {8, 64} <= set(sizes)
                           or not {'batched', 'avx_fma', 'batched_avx_fma'} <= requested):
        parser.error('--stability needs a timed --single-binary scan including 8 and 64 '
                     'with batched, avx_fma and batched_avx_fma variants')
    unknown = requested - (set(variants) - {'candidate'})
    if unknown:
        parser.error('unknown variants: ' + ', '.join(sorted(unknown)))
    variants = {name: value for name, value in variants.items()
                if name == 'candidate' or name in requested}
    sources = {name: source for name in variants}
    if args.avx_fma_baseline:
        if 'avx_fma' not in variants:
            parser.error('--avx-fma-baseline requires --variant avx_fma')
        variants['previous_avx_fma'] = variants['avx_fma']
        sources['previous_avx_fma'] = args.avx_fma_baseline.resolve()
    # Controls run only in the paired reusable workload.
    builds = variants.copy()
    controls = {}
    regression = None
    if args.regression_baseline:
        from regressions import IMPLEMENTATIONS, comparison_metadata
        parent = args.regression_baseline.resolve()
        regression = comparison_metadata(source, parent)
        for name in IMPLEMENTATIONS:
            if name not in variants:
                continue
            controls[name] = 'previous_' + name
            builds[controls[name]] = variants[name]
            sources[controls[name]] = parent
    if args.twiddled_control:
        for name, (feature, selected) in variants.items():
            controls[name] = 'twiddled_' + name
            builds[controls[name]] = (f'{feature},{TWIDDLED}' if feature else TWIDDLED, selected)
            sources[controls[name]] = source
    if args.single_binary:
        # The generated driver replaces the first shard with the full selection.
        groups = {1: sizes}
    else:
        groups = {low: [n for n in sizes if low <= n < low + 20] for low in range(1, 201, 20)}
        groups = {low: group for low, group in groups.items() if group}
    records = []
    reusable = []
    control_samples = []
    with tempfile.TemporaryDirectory(prefix='monarch-planner-audit-') as temporary:
        binaries = {}
        for name, (feature, selected) in builds.items():
            if not selected:
                continue
            shards = [f'scan_{low:03d}_{low + 19:03d}' for low, group in groups.items()
                      if any(n in selected for n in group)]
            verifier = 'planner-audit-verify-only' if args.verify_only else 'planner-audit-verify'
            enabled = verifier if feature is None else feature + ',' + verifier
            if args.reusable:
                enabled += ',reusable-buffers'
            binaries[name] = prepare(HARNESS, sources[name], Path(temporary) / name, env, shards, enabled,
                                     shared_target=Path(temporary) / 'target',
                                     include_rustfft=not (args.verify_only or args.twiddled_control),
                                     selected_sizes=sizes if args.single_binary else (
                                         selected if args.verify_only else None),
                                     single_binary=args.single_binary, stability=args.stability)
        # Verify every measured implementation and case against RustFFT before timing.
        for low, group in groups.items():
            shard = f'scan_{low:03d}_{low + 19:03d}'
            for name, (_, selected) in builds.items():
                subset = [n for n in group if n in selected]
                if subset:
                    print(f'Verifying {shard}: {name}', file=sys.stderr, flush=True)
                    command([str(binaries[name] / shard), ','.join(map(str, subset)), '1', '1', '--verify'], env=env)
        if args.verify_only:
            print(f'Verified all available alternatives for {len(sizes)} sizes against RustFFT.')
            return
        reference = binaries['candidate'] / 'compare_rustfft'
        probes = {}
        if args.probe_rustfft_backends:
            available = command([str(reference), '--available-planners'], env=env).split(',')
            probes = {'rustfft_' + name: name for name in ('scalar', 'sse') if name in available}
        for low, group in groups.items():
            shard = f'scan_{low:03d}_{low + 19:03d}'
            for trial in range(args.trials):
                order = [name for name, (_, selected) in variants.items()
                         if any(n in selected for n in group)]
                # The layout audit already times immutable RustFFT in each paired launch.
                if not args.twiddled_control:
                    order.extend(['rustfft', *probes])
                if trial % 2:
                    order.reverse()
                offset = (trial // 2) % len(order)
                order = order[offset:] + order[:offset]
                for name in order:
                    selected = [n for n in group if n in variants[name][1]] if name in variants else group
                    if not args.twiddled_control:
                        binary = binaries[name] / shard if name in variants else reference
                        print(f'Measuring {shard}, trial {trial + 1}: {name}', file=sys.stderr, flush=True)
                        for (size, precision, direction), value in measure(
                                binary, selected, args.budget_ms, args.rounds, env, probes.get(name)).items():
                            records.append({'size': size, 'precision': precision, 'direction': direction,
                                            'trial': trial + 1, 'implementation': name,
                                            'ns_per_transform': value})
                    if args.reusable and name in variants:
                        # Keep each pair adjacent and reverse the order each trial.
                        runs = [(name, reusable)]
                        if name in controls:
                            runs.append((controls[name], control_samples))
                            if trial % 2:
                                runs.reverse()
                        for build, samples in runs:
                            print(f'Paired buffers {shard}, trial {trial + 1}: {build}', file=sys.stderr, flush=True)
                            pairs = measure(binaries[build] / shard, selected, args.budget_ms,
                                            args.rounds, env, reusable_trial=trial)
                            for (size, precision, direction), (monarch, rustfft) in pairs.items():
                                samples.append({'size': size, 'precision': precision, 'direction': direction,
                                                'trial': trial + 1, 'implementation': name,
                                                'monarch_ns': monarch, 'rustfft_ns': rustfft})
        save_results(args, source, sources, sizes, env, variants, records, probes, reusable,
                     regression, control_samples)
        if args.save_binaries:
            args.save_binaries.mkdir(parents=True, exist_ok=True)
            for name, directory in binaries.items():
                shutil.copy2(directory / 'scan_001_020', args.save_binaries / name)
        if args.stability:
            import stability
            print('Checking process, stack and buffer variability at 8 and 64', file=sys.stderr, flush=True)
            with args.output.with_name('stability.txt').open('w') as summary, redirect_stdout(summary):
                stability.run(binaries, args.output.with_name('stability.csv'), env, args.trials, sizes)


def focused_comparison(document, control_key='previous_reusable'):
    """Compare consecutive launches and track drift in the RustFFT reference."""
    from regressions import IMPLEMENTATIONS
    from scorecard import reusable_trials
    meta = document['metadata']
    variants, trials = meta['variants'], meta['trials']
    paired = {name: v for name, v in variants.items() if name in IMPLEMENTATIONS}
    current = reusable_trials(document['reusable'], variants, trials)
    previous = reusable_trials(document[control_key], paired, trials)
    grouped = {}
    for key, (before, old_reference) in previous.items():
        now, reference = current[key]
        grouped.setdefault(key[:-1], []).append((now / before, reference / old_reference, now / reference))
    for case, ratios in sorted(grouped.items()):
        yield case, tuple(map(statistics.median, zip(*ratios))), sum(r[0] > 1.05 for r in ratios)


def save_results(args, source, sources, sizes, env, variants, records, probes, reusable,
                 regression, control_samples):
    metadata = {'machine': platform.machine(), 'platform': platform.platform(),
                'rustc': command(['rustc', '--version', '--verbose']),
                'revision': command(['git', 'rev-parse', 'HEAD'], cwd=source),
                'dirty_checkout': bool(command(['git', 'status', '--porcelain'], cwd=source)),
                'rustflags': env['RUSTFLAGS'], 'sizes': sizes,
                'single_binary': args.single_binary,
                'stability': args.stability,
                'budget_ms': args.budget_ms, 'rounds': args.rounds, 'trials': args.trials,
                'rustfft_backend_probes': list(probes.values()),
                'rustfft_backend_probe_sizes': sizes if probes else [],
                'correctness_check': 'each measured size/precision/direction against RustFFT on deterministic input',
                'harness_lock_sha256': hashlib.sha256((HARNESS / 'Cargo.lock').read_bytes()).hexdigest(),
                'variants': {name: {'feature': feature, 'sizes': selected}
                             for name, (feature, selected) in variants.items()}}
    if args.avx_fma_baseline:
        previous = sources['previous_avx_fma']
        metadata['avx_fma_baseline_revision'] = command(['git', 'rev-parse', 'HEAD'], cwd=previous)
        metadata['avx_fma_baseline_dirty'] = bool(command(['git', 'status', '--porcelain'], cwd=previous))
    cpuinfo = Path('/proc/cpuinfo')
    if cpuinfo.exists():
        metadata['cpuinfo'] = cpuinfo.read_text()
    elif sys.platform == 'darwin':
        try:
            metadata['cpu_brand'] = command(['sysctl', '-n', 'machdep.cpu.brand_string'],
                                            stderr=subprocess.DEVNULL)
        except (OSError, subprocess.CalledProcessError):
            metadata['cpu_brand'] = 'unavailable'
    args.output.parent.mkdir(parents=True, exist_ok=True)
    document = {'metadata': metadata, 'results': records}
    control_key = 'twiddled_reusable' if args.twiddled_control else 'previous_reusable'
    if regression is not None:
        metadata['regression'] = regression
    if args.twiddled_control:
        metadata['control_feature'] = TWIDDLED
    if regression is not None or args.twiddled_control:
        document[control_key] = control_samples
    if args.reusable:
        from scorecard import reusable_rows
        document['reusable'] = reusable
        metadata['reusable_reference'] = 'process_immutable_with_scratch'
        rows = reusable_rows(document)
        print('Reusable buffers vs immutable RustFFT')
        for key in sorted({k for row in rows for k in row if k.endswith('_over_auto')}):
            ratios = [row[key] for row in rows if key in row]
            print(f'{key.removesuffix("_over_auto")}: {sum(r < 1 for r in ratios)}/{len(ratios)} wins, '
                  f'median time ratio {statistics.median(ratios):.3f}')
        if args.single_binary and (regression is not None or args.twiddled_control):
            labels = ('default/twiddled RustFFT_drift' if args.twiddled_control
                      else 'Monarch/previous RustFFT/previous')
            print(f'build size precision direction {labels} Monarch/RustFFT trials>5%slower')
            for (name, n, precision, direction), ratios, slower in focused_comparison(document, control_key):
                print(f'{name} {n:4d} {precision:9s} {direction:9s}', *(f'{x:15.3f}' for x in ratios),
                      f'{slower}/{args.trials}')
    args.output.write_text(json.dumps(document, indent=2) + '\n')
    if args.twiddled_control:
        return
    if args.reusable:
        print('\nHistorical by-value workload')
    grouped = {}
    for row in records:
        key = row['size'], row['precision'], row['direction']
        grouped.setdefault(key, {}).setdefault(row['implementation'], []).append(row['ns_per_transform'])
    names = tuple(name for name in variants if name != 'candidate')
    print('size precision direction candidate_ns rustfft_ns candidate/rustfft '
          + ' '.join(f'{name}/candidate' for name in names))
    for (size, precision, direction), values in sorted(grouped.items()):
        med = {name: statistics.median(samples) for name, samples in values.items()}
        line = (f'{size:4d} {precision:9s} {direction:9s} {med["candidate"]:12.2f} '
                f'{med["rustfft"]:10.2f} {med["candidate"]/med["rustfft"]:17.3f}')
        for name in names:
            line += f' {med[name]/med["candidate"]:.3f}' if name in med else ' -'
        print(line)
    print(f'Saved trial medians to {args.output}')


if __name__ == '__main__':
    main()
