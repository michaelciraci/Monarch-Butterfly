#!/usr/bin/env python3
"""Run the Rust benchmark in paired CI trials. For local timings use cargo bench."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.dont_write_bytecode = True
from regressions import IMPLEMENTATIONS, command, comparison_metadata, sizes_from_spec
from scorecard import reusable_trials

HARNESS = Path(__file__).resolve().parent
ROOT = HARNESS.parents[1]


def prepare(source, directory):
    """Use this revision's benchmark and lockfile with either library checkout."""
    directory.mkdir()
    (directory / 'src').symlink_to(source / 'src', target_is_directory=True)
    shutil.copyfile(source / 'Cargo.toml', directory / 'Cargo.toml')
    (directory / 'benches').symlink_to(ROOT / 'benches', target_is_directory=True)
    harness = directory / 'crates/benches'
    harness.mkdir(parents=True)
    for name in ('Cargo.toml', 'Cargo.lock'):
        shutil.copyfile(HARNESS / name, harness / name)
    return harness


def build(harness, target, output, sizes, features):
    args = ['cargo', 'build', '--release', '--locked', '--target-dir', str(target)]
    if features:
        args.extend(['--features', ','.join('monarch-butterfly/' + f for f in features)])
    env = dict(os.environ, FFT_SIZES=','.join(map(str, sizes)))
    subprocess.run(args, cwd=harness, env=env, check=True)
    shutil.copy2(target / 'release/fft', output)


def measure(binary, name, trial, reference="auto"):
    text = command([str(binary)], env=dict(os.environ, FFT_TRIAL=str(trial), FFT_REFERENCE=reference))
    for n, precision, direction, monarch, rustfft in csv.reader(text.splitlines()):
        yield dict(size=int(n), precision=precision, direction=direction, trial=trial + 1,
                   implementation=name, monarch_ns=float(monarch), rustfft_ns=float(rustfft))


def run_group(work, builds, sizes, trials, current, control):
    # Compile before measuring so the compiler never competes with the benchmark.
    for binary, (harness, features) in builds.items():
        build(harness, work / 'target', work / binary, sizes, features)
    for trial in range(trials):
        order = list(builds)
        if trial % 2:
            order.reverse()
        for binary in order:
            name = binary.removeprefix('previous_').removeprefix('twiddled_')
            records = current if name == binary else control
            records.extend(measure(work / binary, name, trial))


def focused_comparison(document, control_key='previous_reusable'):
    """Compare consecutive launches and track drift in the RustFFT reference."""
    meta = document['metadata']
    variants, trials = meta['variants'], meta['trials']
    current = reusable_trials(document['reusable'], variants, trials)
    previous = reusable_trials(document[control_key], variants, trials)
    grouped = {}
    for key, (before, old_reference) in previous.items():
        now, reference = current[key]
        grouped.setdefault(key[:-1], []).append((now / before, reference / old_reference, now / reference))
    for case, ratios in sorted(grouped.items()):
        yield case, tuple(map(median, zip(*ratios))), sum(r[0] > 1.05 for r in ratios)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--baseline', type=Path, help='previous checkout for the full scorecard')
    mode.add_argument('--cost', action='store_true', help='compare SIMD factor costs with the standard scheduler')
    mode.add_argument('--scheduled', action='store_true', help='compare scheduled and interleaved on this revision')
    mode.add_argument('--twiddled', action='store_true', help='compare two- and three-row layouts')
    parser.add_argument('--sizes', required=True)
    parser.add_argument('--trials', type=int, default=3)
    parser.add_argument('--output', type=Path, required=True, help='artifact directory')
    args = parser.parse_args()
    sizes = sizes_from_spec(args.sizes)
    if args.trials < 2:
        parser.error('need at least two trials')

    variants = {'candidate': None}
    if platform.machine() == 'x86_64':
        variants.update(IMPLEMENTATIONS)
    meta = dict(automatic_x86=True, machine=platform.machine(), platform=platform.platform(),
                revision=command(['git', 'rev-parse', 'HEAD'], cwd=ROOT),
                dirty_checkout=bool(command(['git', 'status', '--porcelain'], cwd=ROOT)),
                rustc=command(['rustc', '--version', '--verbose']),
                rustflags=os.environ.get('RUSTFLAGS', ''), sizes=sizes, trials=args.trials,
                rounds=3, budget_ms=5, reusable_reference='process_immutable_with_scratch',
                harness_lock_sha256=hashlib.sha256((HARNESS / 'Cargo.lock').read_bytes()).hexdigest(),
                variants={k: dict(feature=v, sizes=sizes) for k, v in variants.items()})
    if Path('/proc/cpuinfo').exists():
        meta['cpuinfo'] = Path('/proc/cpuinfo').read_text()
    elif sys.platform == 'darwin':
        try:
            meta['cpu_brand'] = command(['sysctl', '-n', 'machdep.cpu.brand_string'], stderr=subprocess.DEVNULL)
        except (OSError, subprocess.CalledProcessError):
            meta['cpu_brand'] = 'unavailable'
    if args.baseline:
        meta['regression'] = comparison_metadata(ROOT, args.baseline.resolve())
    elif args.scheduled or args.cost:
        meta['regression'] = dict(revision=meta['revision'], dirty_checkout=meta['dirty_checkout'],
                                  plan_changes=[], declared_sizes=[])
        meta['candidate_feature'] = None if args.cost else 'simd-audit-scheduled'
        meta['control_feature'] = 'planner-audit-standard' if args.cost else 'simd-audit-interleaved'
    else:
        meta['candidate_feature'] = 'planner-audit-coprime'
        meta['control_feature'] = 'planner-audit-twiddled'

    args.output.mkdir(parents=True, exist_ok=True)
    current, control = [], []
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        new = prepare(ROOT, work / 'current')
        if args.baseline:
            old = prepare(args.baseline.resolve(), work / 'baseline')
        builds = {}
        for name, feature in variants.items():
            features = [feature] if feature else []
            if not args.baseline:
                candidate_feature = meta['candidate_feature']
                builds[name] = new, features + ([candidate_feature] if candidate_feature else [])
                prefix = 'twiddled_' if args.twiddled else 'previous_'
                control_feature = meta['control_feature']
                builds[prefix + name] = new, features + ([control_feature] if control_feature else [])
            else:
                builds[name] = new, features
                # Before automatic AVX selection, SSE2 was the x86 default.
                baseline_features = features
                if feature == 'simd-audit-sse2' and feature not in (args.baseline / 'Cargo.toml').read_text():
                    baseline_features = []
                builds['previous_' + name] = old, baseline_features
        # Limit peak compiler memory and use identical batches for each pair.
        batch_size = 10 if sys.platform == 'darwin' else 20
        meta['batch_size'] = batch_size
        for start in range(0, len(sizes), batch_size):
            batch = sizes[start:start + batch_size]
            print(f'Building lengths {batch}', file=sys.stderr, flush=True)
            run_group(work, builds, batch, args.trials, current, control)
            if args.twiddled:
                binaries = args.output / 'bin'
                if len(sizes) > batch_size:
                    binaries /= f'{batch[0]}-{batch[-1]}'
                binaries.mkdir(parents=True, exist_ok=True)
                for name in builds:
                    shutil.copy2(work / name, binaries / name)

    key = 'twiddled_reusable' if args.twiddled else 'previous_reusable'
    document = {'metadata': meta, 'reusable': current, key: control}
    rows = list(focused_comparison(document, key))
    (args.output / 'results.json').write_text(json.dumps(document, indent=2) + '\n')
    label = 'coprime/twiddled' if args.twiddled else 'current/previous'
    if args.scheduled:
        label = 'scheduled/interleaved'
    elif args.cost:
        label = 'cost/standard'
    print(f'backend size precision direction {label} RustFFT_drift Monarch/RustFFT trials>5%slower')
    for (name, n, precision, direction), ratios, slower in rows:
        print(f'{name} {n:4d} {precision:9s} {direction:9s}', *(f'{x:15.3f}' for x in ratios),
              f'{slower}/{args.trials}')


if __name__ == '__main__':
    main()
