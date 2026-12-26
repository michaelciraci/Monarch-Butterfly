#!/usr/bin/env python3
"""Time two checkouts in paired trials. For quick timings use cargo bench."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
from statistics import median
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory

sys.dont_write_bytecode = True
from regressions import IMPLEMENTATIONS, backend_flags, command, comparison_metadata, sizes_from_spec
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
    # The lockfile names this checkout's library version. The other may differ.
    lock = harness / 'Cargo.lock'
    version = re.search(r'^version = ".*"$', (source / 'Cargo.toml').read_text(), re.M)[0]
    lock.write_text(re.sub(r'(name = "monarch-butterfly"\n)version = ".*"', lambda m: m[1] + version, lock.read_text()))
    return harness


def build(harness, target, output, sizes, flags, triple=None):
    args = ['cargo', 'build', '--release', '--locked', '--bin', 'fft', '--target-dir', str(target)]
    if triple:
        args += ['--target', triple]
        target = target / triple
    env = dict(os.environ, FFT_SIZES=','.join(map(str, sizes)))
    # An empty RUSTFLAGS would still hide the repository's Cargo configuration.
    if flags:
        env['RUSTFLAGS'] = flags
    subprocess.run(args, cwd=harness, env=env, check=True)
    shutil.copy2(target / 'release/fft', output)


def measure(binary, name, trial, reference="auto"):
    text = command([str(binary)], env=dict(os.environ, FFT_TRIAL=str(trial), FFT_REFERENCE=reference))
    for n, precision, direction, monarch, rustfft in csv.reader(text.splitlines()):
        yield dict(size=int(n), precision=precision, direction=direction, trial=trial + 1,
                   implementation=name, monarch_ns=float(monarch), rustfft_ns=float(rustfft))


def build_group(work, builds, output, sizes, triple=None):
    """Build one batch. Each backend has its own target, so its flags never
    force a RustFFT rebuild and two backends can compile at once."""
    def backend(name):
        for binary, (harness, flags) in builds.items():
            if binary.removeprefix('previous_') == name:
                build(harness, work / 'target' / name, output / binary, sizes, flags, triple)

    with ThreadPoolExecutor(2) as pool:
        list(pool.map(backend, dict.fromkeys(b.removeprefix('previous_') for b in builds)))


def run_group(work, builds, sizes, trials, current, control, sse=None):
    # Compile before measuring so the compiler never competes with the benchmark.
    build_group(work, builds, work, sizes)
    measure_group(work, builds, trials, current, control, sse)


def measure_group(work, builds, trials, current, control, sse=None):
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
            records.extend(measure(work / binary, name, trial))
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


def host():
    """Describe the machine that runs the benchmark."""
    meta = dict(machine=platform.machine(), platform=platform.platform())
    if Path('/proc/cpuinfo').exists():
        meta['cpuinfo'] = Path('/proc/cpuinfo').read_text()
    elif sys.platform == 'darwin':
        try:
            meta['cpu_brand'] = command(['sysctl', '-n', 'machdep.cpu.brand_string'], stderr=subprocess.DEVNULL)
        except (OSError, subprocess.CalledProcessError):
            meta['cpu_brand'] = 'unavailable'
    return meta


def save(output, meta, current, control, sse):
    document = {'metadata': meta, 'reusable': current, 'previous_reusable': control}
    if sse is not None:
        reusable_trials(sse, {'candidate': meta['variants']['candidate']}, meta['trials'])
        document['rustfft_sse'] = sse
    rows = list(focused_comparison(document))
    (output / 'results.json').write_text(json.dumps(document, indent=2) + '\n')
    print('backend size precision direction current/previous RustFFT_auto_drift Monarch/RustFFT_auto trials>5%slower')
    for (name, n, precision, direction), ratios, slower in rows:
        print(f'{name} {n:4d} {precision:9s} {direction:9s}', *(f'{x:15.3f}' for x in ratios),
              f"{slower}/{meta['trials']}")


def run_built(directory, output):
    """Time the executables that --build left in a directory."""
    plan = json.loads((directory / 'build.json').read_text())
    meta = dict(plan['metadata'], **host())
    if plan['target'].partition('-')[0].replace('aarch64', 'arm64') != meta['machine'].replace('aarch64', 'arm64'):
        raise ValueError(f"{plan['target']} executables cannot run natively on {meta['machine']}")
    current, control = [], []
    sse = [] if meta['variants'].get('candidate', {}).get('flags') else None
    for batch in plan['batches']:
        print(f'Timing batch {batch}', file=sys.stderr, flush=True)
        measure_group(directory / batch, plan['binaries'], meta['trials'], current, control, sse)
    output.mkdir(parents=True, exist_ok=True)
    save(output, meta, current, control, sse)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--current', type=Path, default=ROOT, help='checkout to measure (default this one)')
    parser.add_argument('--baseline', type=Path, help='previous checkout for the full scorecard')
    parser.add_argument('--sizes')
    parser.add_argument('--trials', type=int, default=3)
    parser.add_argument('--output', type=Path, required=True, help='artifact directory')
    parser.add_argument('--backends', default='sse2,avx,fma', help='x86 backends to measure (default %(default)s)')
    parser.add_argument('--build', metavar='TRIPLE', help='only build for this target. RUSTFLAGS must name the CPU')
    parser.add_argument('--run', type=Path, metavar='DIR', help='only time the --output directory of a --build')
    args = parser.parse_args()
    if args.run:
        run_built(args.run, args.output)
        return
    if not args.baseline or not args.sizes:
        parser.error('--baseline and --sizes are required')
    sizes = sizes_from_spec(args.sizes)
    if args.trials < 2:
        parser.error('need at least two trials')

    selected = args.backends.split(',')
    if not set(selected).issubset(X86_BACKENDS):
        parser.error('expected --backends from ' + ','.join(X86_BACKENDS))
    base = os.environ.get('RUSTFLAGS', '')
    if args.build and 'target-cpu=native' in base:
        parser.error('name the CPU of the other machine instead of target-cpu=native')
    variants, build_flags = {'candidate': ''}, {'candidate': base}
    if (args.build or platform.machine()).startswith('x86_64'):
        variants = {name: IMPLEMENTATIONS[name] for key, name in X86_BACKENDS.items() if key in selected}
        build_flags = {name: backend_flags(name, base, args.build) for name in variants}
    source = args.current.resolve()
    batch_size = 20
    meta = dict(revision=command(['git', 'rev-parse', 'HEAD'], cwd=source),
                dirty_checkout=bool(command(['git', 'status', '--porcelain'], cwd=source)),
                rustc=command(['rustc', '--version', '--verbose']),
                rustflags=base, sizes=sizes, trials=args.trials, batch_size=batch_size,
                rounds=3, budget_ms=5, reusable_reference='process_immutable_with_scratch',
                harness_lock_sha256=hashlib.sha256((HARNESS / 'Cargo.lock').read_bytes()).hexdigest(),
                variants={k: dict(flags=v, sizes=sizes) for k, v in variants.items()})
    meta['regression'] = comparison_metadata(source, args.baseline.resolve())

    args.output.mkdir(parents=True, exist_ok=True)
    current, control = [], []
    sse = [] if variants.get('candidate') else None
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        new = prepare(source, work / 'current')
        old = prepare(args.baseline.resolve(), work / 'baseline')
        builds = {}
        for name, flags in build_flags.items():
            builds[name] = new, flags
            builds['previous_' + name] = old, flags
        # Limit peak compiler memory and use identical batches for each pair.
        batches = [sizes[start:start + batch_size] for start in range(0, len(sizes), batch_size)]
        for i, batch in enumerate(batches):
            print(f'Building lengths {batch}', file=sys.stderr, flush=True)
            if args.build:
                (args.output / str(i)).mkdir()
                build_group(work, builds, args.output / str(i), batch, args.build)
            else:
                run_group(work, builds, batch, args.trials, current, control, sse)
        if args.build:
            plan = dict(target=args.build, metadata=meta, binaries=list(builds),
                        batches=[str(i) for i in range(len(batches))])
            (args.output / 'build.json').write_text(json.dumps(plan, indent=2) + '\n')
            return
    save(args.output, dict(meta, **host()), current, control, sse)


if __name__ == '__main__':
    main()
