#!/usr/bin/env python3
"""Compare available planner alternatives on one host and a range of FFT sizes."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from paired_scan import HARNESS, command, measure, prepare
from scan import sizes_from_spec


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


def alternative(n):
    return (n > 1 and (n & (n - 1) == 0 or n in (9, 81)
                       or (n >= 6 and n % 3 == 0 and (n // 3) & (n // 3 - 1) == 0)
                       or (n > 9 and n % 2 == 1 and not prime(n))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--sizes', default='1-200')
    parser.add_argument('--trials', type=int, default=3)
    parser.add_argument('--rounds', type=int, default=3)
    parser.add_argument('--budget-ms', type=int, default=3)
    parser.add_argument('--single-binary', action='store_true',
                        help='compile up to 20 selected sizes together for each implementation')
    parser.add_argument('--verify-only', action='store_true', help='verify all selected variants without timing')
    parser.add_argument('--variant', action='append', help='only measure this named alternative; may be repeated')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if min(args.trials, args.rounds, args.budget_ms) < 1:
        parser.error('trials, rounds, and budget must be positive')
    if not args.verify_only and args.output is None:
        parser.error('--output is required unless --verify-only is set')
    sizes = sizes_from_spec(args.sizes)
    if args.single_binary and len(sizes) > 20:
        parser.error('--single-binary accepts at most 20 sizes')
    source = args.source.resolve()
    env = os.environ.copy()
    env.setdefault('RUSTFLAGS', '-C target-cpu=native')
    env.pop('CARGO_TARGET_DIR', None)
    if args.verify_only:
        # Verification does not report timings; faster builds make a full sweep practical.
        env['CARGO_PROFILE_RELEASE_OPT_LEVEL'] = '0'

    variants = {
        'candidate': (None, sizes),
        'alternative': ('planner-audit-alternative', [n for n in sizes if alternative(n)]),
        'bluestein': ('planner-audit-bluestein', [n for n in sizes if n > 2 and prime(n)]),
        'rader': ('experimental-rader', [n for n in sizes if rader(n)]),
        'direct': ('force-direct-primes', [n for n in sizes if n >= 160 and rader(n)]),
        'odd81': ('planner-audit-odd', [n for n in sizes if n == 81]),
        'generic9': ('planner-audit-composite', [n for n in sizes if n == 9]),
        'radix3_first': ('planner-audit-radix3-first',
                         [n for n in sizes if n >= 96 and n % 3 == 0
                          and (n // 3) & (n // 3 - 1) == 0]),
        'batched': ('planner-audit-batched', [n for n in sizes if n in (32, 36, 64, 72, 128, 144)]),
        'base12': ('planner-audit-base12', [n for n in sizes if n in (12, 72, 84, 96, 144, 192)]),
        'shared_radix3': ('planner-audit-shared-radix3', [n for n in sizes if n in (6, 12, 24, 48)]),
        'avx_backend': ('simd-audit-avx', sizes),
        'avx_fma': ('simd-audit-fma', sizes),
        'fused_radix4': ('planner-audit-fused-radix4',
                         [n for n in sizes if n % 4 == 0 and n & (n - 1) != 0
                          and n not in (12, 24, 48)]),
    }
    if args.variant:
        unknown = set(args.variant) - (set(variants) - {'candidate'})
        if unknown:
            parser.error('unknown variants: ' + ', '.join(sorted(unknown)))
        variants = {name: value for name, value in variants.items()
                    if name == 'candidate' or name in args.variant}
    else:
        # Run these experiments only when requested explicitly.
        del variants['batched']
        del variants['base12']
        del variants['shared_radix3']
        del variants['fused_radix4']
        del variants['avx_backend']
        del variants['avx_fma']
    groups = {low: [n for n in sizes if low <= n < low + 20] for low in range(1, 201, 20)}
    groups = {low: group for low, group in groups.items() if group}
    if args.single_binary:
        # Reuse the first scan target in the temporary harness.
        groups = {1: sizes}
    records = []
    with tempfile.TemporaryDirectory(prefix='monarch-planner-audit-') as temporary:
        binaries = {}
        for name, (feature, selected) in variants.items():
            if not selected:
                continue
            shards = [f'scan_{low:03d}_{low + 19:03d}' for low, group in groups.items()
                      if any(n in selected for n in group)]
            verifier = 'planner-audit-verify-only' if args.verify_only else 'planner-audit-verify'
            enabled = verifier if feature is None else feature + ',' + verifier
            binaries[name] = prepare(HARNESS, source, Path(temporary) / name, env, shards, enabled,
                                     shared_target=Path(temporary) / 'target',
                                     include_rustfft=not args.verify_only,
                                     selected_sizes=sizes if args.single_binary else (
                                         selected if args.verify_only else None),
                                     single_binary=args.single_binary)
        # Verify every measured implementation and case against RustFFT before timing.
        for low, group in groups.items():
            shard = f'scan_{low:03d}_{low + 19:03d}'
            for name, (_, selected) in variants.items():
                subset = [n for n in group if n in selected]
                if subset:
                    print(f'Verifying {shard}: {name}', file=sys.stderr, flush=True)
                    command([str(binaries[name] / shard), ','.join(map(str, subset)), '1', '1', '--verify'], env=env)
        if args.verify_only:
            print(f'Verified all available alternatives for {len(sizes)} sizes against RustFFT.')
            return
        for low, group in groups.items():
            shard = f'scan_{low:03d}_{low + 19:03d}'
            for trial in range(args.trials):
                order = [name for name, (_, selected) in variants.items()
                         if any(n in selected for n in group)] + ['rustfft']
                if trial % 2:
                    order.reverse()
                offset = (trial // 2) % len(order)
                order = order[offset:] + order[:offset]
                for name in order:
                    selected = group if name == 'rustfft' else [n for n in group if n in variants[name][1]]
                    binary = (binaries['candidate'] / 'compare_rustfft' if name == 'rustfft'
                              else binaries[name] / shard)
                    print(f'Measuring {shard}, trial {trial + 1}: {name}', file=sys.stderr, flush=True)
                    for (size, precision, direction), value in measure(
                            binary, selected, args.budget_ms, args.rounds, env).items():
                        records.append({'size': size, 'precision': precision, 'direction': direction,
                                        'trial': trial + 1, 'implementation': name,
                                        'ns_per_transform': value})
    metadata = {'machine': platform.machine(), 'platform': platform.platform(),
                'rustc': command(['rustc', '--version', '--verbose']),
                'revision': command(['git', 'rev-parse', 'HEAD'], cwd=source),
                'dirty_checkout': bool(command(['git', 'status', '--porcelain'], cwd=source)),
                'rustflags': env['RUSTFLAGS'], 'sizes': sizes,
                'single_binary': args.single_binary,
                'budget_ms': args.budget_ms, 'rounds': args.rounds, 'trials': args.trials,
                'correctness_check': 'each measured size/precision/direction against RustFFT on deterministic input',
                'harness_lock_sha256': hashlib.sha256((HARNESS / 'Cargo.lock').read_bytes()).hexdigest(),
                'variants': {name: {'feature': feature, 'sizes': selected}
                             for name, (feature, selected) in variants.items()}}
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
    args.output.write_text(json.dumps({'metadata': metadata, 'results': records}, indent=2) + '\n')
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
