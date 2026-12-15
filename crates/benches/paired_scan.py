#!/usr/bin/env python3
"""Compare two source trees and RustFFT on the same host with alternating trials."""

import argparse
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import sys
import tempfile

# Importing scan must not make a clean candidate checkout appear modified.
sys.dont_write_bytecode = True
from scan import sizes_from_spec

HARNESS = Path(__file__).resolve().parent


def command(args, **kwargs):
    return subprocess.check_output(args, text=True, **kwargs).strip()


def prepare(root, source, destination, env, shards, feature=None, shared_target=None,
            include_rustfft=True, selected_sizes=None, single_binary=False, stability=False):
    # Use exactly the same harness and dependencies for both source revisions.
    shutil.copytree(root, destination, ignore=shutil.ignore_patterns('target', 'results', '__pycache__'))
    # The AVX job also builds the parent of the most recent library change.
    # Only swap the call adapter so both revisions keep the same timing loop.
    if 'A: AsRef<[Complex<T>]>' in (source / 'src/lib.rs').read_text():
        shutil.copyfile(root / 'src/legacy_scan_api.rs', destination / 'src/scan_api.rs')
    if selected_sizes is not None:
        # Focused audits compile the same size list for every variant. Normal
        # timed scans retain the standard shards for historical comparisons.
        for name in shards:
            low, high = map(int, name.removeprefix('scan_').split('_'))
            selected = [n for n in selected_sizes if single_binary or low <= n <= high]
            cases = ''.join(f'    scan_support::cases::<{n}>(),\n' for n in selected)
            driver = 'stability' if stability else 'scan_support'
            args = '&[\n' + cases + '    ]'
            if stability:
                probes = ''.join(f'    ({n}, scan_support::probe::<{n}>),\n' for n in selected)
                args += ', &[\n' + probes + '    ]'
            (destination / 'src' / 'bin' / f'{name}.rs').write_text(
                f'#[path = "../{driver}.rs"]\nmod scan_support;\n\n'
                f'fn main() {{\n    scan_support::main({args});\n}}\n')
    manifest = destination / 'Cargo.toml'
    contents = manifest.read_text()
    old = 'path = "../../"'
    if contents.count(old) != 1:
        raise ValueError('unexpected Monarch dependency in benchmark manifest')
    contents = contents.replace(old, 'path = ' + json.dumps(str(source)))
    if destination.name == 'baseline':
        # Baselines never enable experiments and may predate their Cargo features.
        for dependency_feature in ('force-direct-primes', 'experimental-rader',
                                   'planner-audit-shared-radix3', 'planner-audit-base12',
                                   'planner-audit-batched', 'simd-audit-avx', 'simd-audit-fma'):
            contents = contents.replace(f'"monarch-butterfly/{dependency_feature}"', '')
    manifest.write_text(contents)
    build_env = env.copy()
    target = shared_target if shared_target is not None else destination / 'target'
    build_env['CARGO_TARGET_DIR'] = str(target)
    output = destination / 'bin' if shared_target is not None else target / 'release'
    if shared_target is not None:
        output.mkdir()
    for name in [*shards, *(['compare_rustfft'] if destination.name == 'candidate' and include_rustfft else [])]:
        print(f'Building {destination.name}: {name}', file=sys.stderr, flush=True)
        subprocess.run(['cargo', 'build', '--manifest-path', str(manifest), '--release',
                        '--features', ('rustfft-compare' if name == 'compare_rustfft'
                                       else feature if feature is not None
                                       else 'force-direct-primes' if destination.name == 'direct'
                                       else 'experimental-rader' if destination.name == 'rader'
                                       else 'perf-scan'),
                        '--bin', name, '--jobs', '1', '--locked'],
                       cwd=destination, env=build_env, check=True)
        if shared_target is not None:
            shutil.copy2(target / 'release' / name, output / name)
    return output


def measure(binary, sizes, budget, rounds, env, backend=None, *, reusable_trial=None):
    args = [str(binary), ','.join(map(str, sizes)), str(budget), str(rounds)]
    if backend is not None:
        args.append(backend)
    if reusable_trial is not None:
        args.extend(['--reusable', str(reusable_trial)])
    output = command(args, env=env)
    rows = list(csv.DictReader(io.StringIO(output)))
    result = {}
    for row in rows:
        key = (int(row['size']), row['precision'], row['direction'])
        value = float(row['ns_per_transform'])
        if key in result or not math.isfinite(value) or value <= 0:
            raise ValueError(f'invalid or duplicate result: {key}')
        if reusable_trial is not None:
            reference = float(row['rustfft_ns'])
            if not math.isfinite(reference) or reference <= 0:
                raise ValueError(f'invalid immutable RustFFT result: {key}')
            value = (value, reference)
        result[key] = value
    expected = {(n, p, d) for n in sizes for p in ('f32', 'f64') for d in ('forward', 'inverse')}
    if result.keys() != expected:
        raise ValueError(f'incomplete results from {binary}')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', type=Path, required=True, help='baseline source checkout')
    parser.add_argument('--candidate', type=Path, required=True, help='candidate source checkout')
    parser.add_argument('--sizes', default='17,19,23,29,31,37,41,43,61,62,67,70,71,73,89,93,97,101,103,107,109,113,124,127,151,157,163,167,173,179,181,191,193,197,199')
    parser.add_argument('--trials', type=int, default=3, help='alternating outer trials')
    parser.add_argument('--rounds', type=int, default=3, help='measurement rounds per case per trial')
    parser.add_argument('--budget-ms', type=int, default=5)
    parser.add_argument('--probe-direct', action='store_true',
                        help='also benchmark a temporary candidate with direct primes through 200')
    parser.add_argument('--probe-rader', action='store_true',
                        help='also benchmark the experimental Rader planner')
    parser.add_argument('--probe-rustfft-backends', action='store_true',
                        help='compare RustFFT scalar and available SSE planners on selected sizes')
    parser.add_argument('--backend-probe-sizes', default='163,181,193,197,199',
                        help='sizes to probe, intersected with --sizes')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    sizes = sorted(sizes_from_spec(args.sizes))
    backend_sizes = set(sizes_from_spec(args.backend_probe_sizes)) & set(sizes)
    if min(args.trials, args.rounds, args.budget_ms) < 1:
        parser.error('trials, rounds, and budget must be positive')
    sources = {'baseline': args.baseline.resolve(), 'candidate': args.candidate.resolve()}
    revisions = {key: command(['git', 'rev-parse', 'HEAD'], cwd=path) for key, path in sources.items()}
    dirty = {key: bool(command(['git', 'status', '--porcelain'], cwd=path)) for key, path in sources.items()}
    same_source = (sources['baseline'] == sources['candidate'] or
                   (revisions['baseline'] == revisions['candidate'] and not any(dirty.values())))
    env = os.environ.copy()
    # Both builds and RustFFT see the same host features. Explicitly override any
    # inherited target directory so the two revisions cannot share binaries.
    env.setdefault('RUSTFLAGS', '-C target-cpu=native')
    env.pop('CARGO_TARGET_DIR', None)
    groups = {low: [n for n in sizes if low <= n < low + 20] for low in range(1, 201, 20)}
    groups = {low: group for low, group in groups.items() if group}
    shards = [f'scan_{low:03d}_{low + 19:03d}' for low in groups]
    records = []
    with tempfile.TemporaryDirectory(prefix='monarch-paired-') as temporary:
        temporary = Path(temporary)
        binaries = {'candidate': prepare(HARNESS, sources['candidate'], temporary / 'candidate', env, shards)}
        rustfft_backends = []
        if args.probe_rustfft_backends and backend_sizes:
            available = command([str(binaries['candidate'] / 'compare_rustfft'),
                                 '--available-planners'], env=env).split(',')
            rustfft_backends = [name for name in ('scalar', 'sse') if name in available]
        if same_source:
            print('Baseline and candidate are the same source; reusing the binary', file=sys.stderr, flush=True)
            binaries['baseline'] = binaries['candidate']
        else:
            binaries['baseline'] = prepare(HARNESS, sources['baseline'], temporary / 'baseline', env, shards)
        if args.probe_direct or args.probe_rader:
            # Run the focused correctness checks on an isolated copy, so local
            # checkouts do not gain a generated lockfile or build artifacts.
            probe = temporary / 'direct-source'
            shutil.copytree(sources['candidate'], probe, ignore=shutil.ignore_patterns(
                '.git', 'target', 'crates', 'expanded.rs', 'HANDOFF.md', '__pycache__'))
            if not (probe / 'Cargo.lock').exists():
                subprocess.run(['cargo', 'generate-lockfile', '--manifest-path', str(probe / 'Cargo.toml')],
                               cwd=probe, env=env, check=True)
            for enabled, feature, test_name in (
                    (args.probe_direct, 'force-direct-primes', 'prime_planner'),
                    (args.probe_rader, 'experimental-rader', 'rader'),
                    (args.probe_rader, 'experimental-rader', 'rader_large'),
                    (args.probe_rader, 'experimental-rader', 'rader_signals')):
                if enabled:
                    print(f'Testing {feature}', file=sys.stderr, flush=True)
                    subprocess.run(['cargo', 'test', '--manifest-path', str(probe / 'Cargo.toml'),
                                    '--locked', '--features', feature, '--test', test_name, '--jobs', '1'],
                                   cwd=probe, env=env, check=True)
        if args.probe_direct:
            binaries['direct'] = prepare(HARNESS, sources['candidate'], temporary / 'direct', env, shards)
        if args.probe_rader:
            binaries['rader'] = prepare(HARNESS, sources['candidate'], temporary / 'rader', env, shards)
        for low, group in groups.items():
            shard = f'scan_{low:03d}_{low + 19:03d}'
            for trial in range(args.trials):
                # Alternate direction and rotate positions to reduce drift bias.
                order = ['baseline', 'candidate']
                if args.probe_direct:
                    order.append('direct')
                if args.probe_rader:
                    order.append('rader')
                order.append('rustfft')
                probe_group = [n for n in group if n in backend_sizes]
                if probe_group:
                    order.extend('rustfft_' + backend for backend in rustfft_backends)
                if trial % 2:
                    order.reverse()
                offset = (trial // 2) % len(order)
                order = order[offset:] + order[:offset]
                for implementation in order:
                    binary = (binaries['candidate'] / 'compare_rustfft' if implementation.startswith('rustfft')
                              else binaries[implementation] / shard)
                    print(f'Measuring {shard}, trial {trial + 1}: {implementation}', file=sys.stderr, flush=True)
                    backend = implementation.removeprefix('rustfft_') if implementation.startswith('rustfft_') else None
                    measured_sizes = probe_group if backend else group
                    for (size, precision, direction), value in measure(
                            binary, measured_sizes, args.budget_ms, args.rounds, env, backend).items():
                        records.append({'size': size, 'precision': precision, 'direction': direction,
                                        'trial': trial + 1, 'implementation': implementation,
                                        'ns_per_transform': value})
    metadata = {'platform': platform.platform(), 'machine': platform.machine(),
                'processor': platform.processor(), 'rustc': command(['rustc', '--version', '--verbose']),
                'cargo': command(['cargo', '--version']), 'rustflags': env['RUSTFLAGS'],
                'harness_lock_sha256': hashlib.sha256((HARNESS / 'Cargo.lock').read_bytes()).hexdigest(),
                'revisions': revisions,
                'dirty_checkouts': dirty, 'baseline_binary_reused': same_source,
                'sizes': sizes, 'budget_ms': args.budget_ms, 'rounds': args.rounds, 'trials': args.trials,
                'direct_probe': args.probe_direct,
                'direct_probe_feature': 'force-direct-primes' if args.probe_direct else None,
                'rader_probe_feature': 'experimental-rader' if args.probe_rader else None,
                'rustfft_backend_probe_sizes': sorted(backend_sizes) if args.probe_rustfft_backends else [],
                'rustfft_backend_probes': rustfft_backends}
    cpuinfo = Path('/proc/cpuinfo')
    if cpuinfo.exists():
        metadata['cpuinfo'] = cpuinfo.read_text()
    elif sys.platform == 'darwin':
        try:
            metadata['cpu_brand'] = command(['sysctl', '-n', 'machdep.cpu.brand_string'], stderr=subprocess.DEVNULL)
        except (OSError, subprocess.CalledProcessError):
            metadata['cpu_brand'] = 'unavailable'
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({'metadata': metadata, 'results': records}, indent=2) + '\n')
    grouped = {}
    for row in records:
        key = (row['size'], row['precision'], row['direction'])
        grouped.setdefault(key, {}).setdefault(row['implementation'], []).append(row['ns_per_transform'])
    header = 'size precision direction baseline_ns candidate_ns rustfft_ns candidate/baseline candidate/rustfft'
    print(header + (' direct_ns direct/candidate' if args.probe_direct else '')
          + (' rader_feature_ns rader_feature/candidate' if args.probe_rader else '')
          + (' rader_feature/direct' if args.probe_rader and args.probe_direct else '')
          + ''.join(f' rustfft_{name}_ns {name}/auto' for name in rustfft_backends))
    for (size, precision, direction), values in sorted(grouped.items()):
        med = {name: statistics.median(samples) for name, samples in values.items()}
        line = (f"{size:4d} {precision:9s} {direction:9s} {med['baseline']:11.2f} "
                f"{med['candidate']:12.2f} {med['rustfft']:10.2f} "
                f"{med['candidate']/med['baseline']:18.3f} {med['candidate']/med['rustfft']:17.3f}")
        if args.probe_direct:
            line += f" {med['direct']:9.2f} {med['direct']/med['candidate']:16.3f}"
        if args.probe_rader:
            line += f" {med['rader']:9.2f} {med['rader']/med['candidate']:15.3f}"
        if args.probe_rader and args.probe_direct:
            line += f" {med['rader']/med['direct']:12.3f}"
        for backend in rustfft_backends:
            value = med.get('rustfft_' + backend)
            line += f' {value:.2f} {value/med["rustfft"]:.3f}' if value is not None else ' - -'
        print(line)
    print(f'Saved trial medians to {args.output}')


if __name__ == '__main__':
    main()
