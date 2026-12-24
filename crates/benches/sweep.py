#!/usr/bin/env python3
"""Time two checkouts in paired trials. For quick timings use cargo bench."""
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

X86_BACKENDS = {'sse2': 'candidate', 'avx': 'avx_backend', 'fma': 'avx_fma'}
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


def run_group(work, builds, sizes, trials, current, control, sse=None, *, reference='auto'):
    # Compile before measuring so the compiler never competes with the benchmark.
    for binary, (harness, features) in builds.items():
        build(harness, work / 'target', work / binary, sizes, features)
    for trial in range(trials):
        order = list(builds)
        if trial % 2:
            order.reverse()
        # Keep the primary launches adjacent. Alternate the extra
        # reference before and after the entire block on the same binary.
        if sse is not None and trial % 2:
            sse.extend(measure(work / 'candidate', 'candidate', trial, 'sse'))
        for binary in order:
            name = binary.removeprefix('previous_')
            records = current if name == binary else control
            records.extend(measure(work / binary, name, trial, reference))
        if sse is not None and not trial % 2:
            sse.extend(measure(work / 'candidate', 'candidate', trial, 'sse'))


def focused_comparison(document):
    """Compare consecutive launches and track drift in the RustFFT reference."""
    meta = document['metadata']
    variants, trials = meta['variants'], meta['trials']
    current = reusable_trials(document['reusable'], variants, trials)
    previous = reusable_trials(document['previous_reusable'], variants, trials)
    grouped = {}
    for key, (before, old_reference) in previous.items():
        now, reference = current[key]
        grouped.setdefault(key[:-1], []).append((now / before, reference / old_reference, now / reference))
    for case, ratios in sorted(grouped.items()):
        yield case, tuple(map(median, zip(*ratios))), sum(r[0] > 1.05 for r in ratios)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', type=Path, required=True, help='previous checkout for the full scorecard')
    parser.add_argument('--sizes', required=True)
    parser.add_argument('--trials', type=int, default=3)
    parser.add_argument('--output', type=Path, required=True, help='artifact directory')
    parser.add_argument('--backends', default='sse2,avx,fma', help='x86 backends to measure (default %(default)s)')
    args = parser.parse_args()
    sizes = sizes_from_spec(args.sizes)
    if args.trials < 2:
        parser.error('need at least two trials')

    selected = args.backends.split(',')
    if not set(selected).issubset(X86_BACKENDS):
        parser.error('expected --backends from ' + ','.join(X86_BACKENDS))
    variants = {'candidate': None}
    if platform.machine() == 'x86_64':
        variants = {name: IMPLEMENTATIONS[name] for key, name in X86_BACKENDS.items() if key in selected}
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
    meta['regression'] = comparison_metadata(ROOT, args.baseline.resolve())

    args.output.mkdir(parents=True, exist_ok=True)
    current, control = [], []
    sse = [] if variants.get('candidate') == 'simd-audit-sse2' else None
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        new = prepare(ROOT, work / 'current')
        old = prepare(args.baseline.resolve(), work / 'baseline')
        builds = {}
        for name, feature in variants.items():
            features = [feature] if feature else []
            builds[name] = new, features
            # Before automatic AVX selection, SSE2 was the x86 default.
            baseline_features = features
            if feature == 'simd-audit-sse2' and feature not in (args.baseline / 'Cargo.toml').read_text():
                baseline_features = []
            builds['previous_' + name] = old, baseline_features
        # Limit peak compiler memory and use identical batches for each pair.
        batch_size = 20
        meta['batch_size'] = batch_size
        for start in range(0, len(sizes), batch_size):
            batch = sizes[start:start + batch_size]
            print(f'Building lengths {batch}', file=sys.stderr, flush=True)
            run_group(work, builds, batch, args.trials, current, control, sse)

    document = {'metadata': meta, 'reusable': current, 'previous_reusable': control}
    if sse is not None:
        reusable_trials(sse, {'candidate': meta['variants']['candidate']}, args.trials)
        document['rustfft_sse'] = sse
    rows = list(focused_comparison(document))
    (args.output / 'results.json').write_text(json.dumps(document, indent=2) + '\n')
    print('backend size precision direction current/previous RustFFT_auto_drift Monarch/RustFFT_auto trials>5%slower')
    for (name, n, precision, direction), ratios, slower in rows:
        print(f'{name} {n:4d} {precision:9s} {direction:9s}', *(f'{x:15.3f}' for x in ratios),
              f'{slower}/{args.trials}')


if __name__ == '__main__':
    main()
