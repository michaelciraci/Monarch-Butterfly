"""Collect paired candidate timings in immutable, independently replayable shards."""
import argparse
import csv
from datetime import datetime, timezone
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
from tempfile import TemporaryDirectory
from uuid import uuid4

from analyze_families import RADICES, factors
import family_audit
import plan_asm
from sweep import HARNESS, ROOT, command, measure, reusable_trials, sizes_from_spec

SCHEMA = 2
TARGETS = {
    'native': '-C target-cpu=native',
    'native-no-avx512': '-C target-cpu=native -C target-feature=-avx512f',
    'x86-64-v3': '-C target-cpu=x86-64-v3',
    'x86-64': '-C target-cpu=x86-64',
}
BACKENDS = ('native', 'sse2', 'avx', 'fma')


def variants(sizes, backend):
    """One binary per first radix, restricted to the lengths it supports."""
    plans = {'production': dict(height=0, sizes=sizes)}
    for h in (1, *RADICES):
        eligible = [n for n in sizes if n % h == 0 and n // h in RADICES and (h == 1 or n // h >= 4)]
        if eligible:
            plans['direct' if h == 1 else f'mixed-{h}'] = dict(height=h, sizes=eligible)
    # Reuse the focused experiments' feature definitions and case filters.
    for study, targets in family_audit.TARGETS.items():
        eligible = sorted(set(sizes).intersection(targets))
        if not eligible or (study in family_audit.SSE_ONLY and backend != 'sse2'):
            continue
        builds = family_audit.configuration(study, backend)
        flags = [flag for build in builds.values() for flag in build['features']
                 if flag.startswith('planner-audit-')]
        flag, = flags
        plans[flag.removeprefix('planner-audit-')] = dict(height=0, sizes=eligible, study=study, flag=flag)
    return plans


def schedule(names, trial):
    # Rotate between pairs and reverse within each pair to balance time drift.
    order = list(names)
    i = (trial // 2) % len(order)
    order = order[i:] + order[:i]
    return order[::-1] if trial % 2 else order


def cpu_model():
    if sys.platform == 'darwin':
        try:
            return command(['sysctl', '-n', 'machdep.cpu.brand_string'], stderr=subprocess.DEVNULL)
        except (OSError, subprocess.CalledProcessError):
            return 'unknown'
    if Path('/proc/cpuinfo').exists():
        cores = Path('/proc/cpuinfo').read_text().split('\n\n')
        models = set()
        for core in cores:
            fields = dict(tuple(part.strip() for part in line.split(':', 1))
                          for line in core.splitlines() if ':' in line)
            if 'model name' in fields:
                models.add(fields['model name'])
            elif 'CPU part' in fields:
                models.add(' '.join(fields.get(k, '?') for k in
                                    ('CPU implementer', 'CPU part', 'CPU variant', 'CPU revision')))
        if models:
            return ' / '.join(sorted(models))
    return platform.processor() or 'unknown'


def fingerprint():
    digest = hashlib.sha256()
    files = [ROOT / 'Cargo.toml', HARNESS / 'Cargo.toml', HARNESS / 'Cargo.lock',
             *(p for p in HARNESS.glob('*.py') if not p.name.startswith('test_')),
             *(ROOT / 'src').rglob('*.rs'), *(ROOT / 'benches').rglob('*.rs')]
    for path in sorted(files):
        digest.update(str(path.relative_to(ROOT)).encode() + b'\0' + path.read_bytes() + b'\0')
    return digest.hexdigest()


def target_features(flags):
    cfg = command(['rustc', *flags.split(), '--print', 'cfg'])
    return sorted(re.findall(r'target_feature="([^"]+)"', cfg))


def check_target(meta, name, features):
    if name != 'native' and meta['machine'] != 'x86_64':
        raise ValueError('x86 compiler targets require an x86-64 host')
    if name == 'native' and features != meta['features']:
        raise ValueError('native compiler features changed')
    missing = set(features) - set(meta['features'])
    if missing:
        raise ValueError(f'{name} requires unavailable features {sorted(missing)}')
    backend = meta['backend']
    required = {'native': set(), 'sse2': {'sse2'}, 'avx': {'avx'}, 'fma': {'avx', 'fma'}}
    if backend != 'native' and (meta['machine'] != 'x86_64' or not required[backend].issubset(features)):
        raise ValueError(f'{backend} unavailable on {name}')
    if name == 'native-no-avx512':
        if 'avx512f' not in meta['features']:
            raise ValueError('host does not enable AVX-512')
        if any(f.startswith('avx512') for f in features):
            raise ValueError('compiler still enables AVX-512')


def profiles(meta, requested):
    auto = requested == ['compare']
    if auto:
        requested = ['native']
        if meta['machine'] == 'x86_64':
            if 'avx512f' in meta['features']:
                requested.append('native-no-avx512')
            requested.append('x86-64-v3')
            if meta['backend'] in ('sse2', 'native'):
                requested.append('x86-64')
    if 'native' not in requested or 'compare' in requested or len(set(requested)) != len(requested):
        raise ValueError('choose compare alone or distinct targets including native')
    if len(requested) > 1 and meta['machine'] != 'x86_64':
        raise ValueError('x86 compiler targets require an x86-64 host')
    result = {}
    for name in requested:
        features = target_features(TARGETS[name])
        try:
            check_target(meta, name, features)
        except ValueError as exc:
            if auto and name == 'x86-64-v3':
                print(f'Skipping {exc}', file=sys.stderr)
                continue
            raise
        result[name] = dict(rustflags=TARGETS[name], features=features)
    return result


def metadata(backend):
    features = target_features(TARGETS['native'])
    machine = platform.machine()
    check_target(dict(backend=backend, machine=machine, features=features), 'native', features)
    cpus = command(['rustc', '--print', 'target-cpus'])
    native = re.search(r'\(currently ([^)]+)\)', cpus)
    return dict(machine=machine, system=platform.system(), platform=platform.platform(),
                cpu=cpu_model(), microarchitecture=native[1] if native else 'unknown',
                backend=backend, features=features,
                rustc=command(['rustc', '-vV']), revision=command(['git', 'rev-parse', 'HEAD'], cwd=ROOT),
                dirty=bool(command(['git', 'status', '--porcelain'], cwd=ROOT)), source=fingerprint(),
                lock=hashlib.sha256((HARNESS / 'Cargo.lock').read_bytes()).hexdigest(),
                ci_run=os.getenv('GITHUB_RUN_ID'), ci_job=os.getenv('GITHUB_JOB'))


def build(work, target, binary, plan, backend, flags, archive):
    features = ['monarch-butterfly/plan-lab']
    if backend != 'native':
        features.append('monarch-butterfly/simd-audit-' + backend)
    if 'flag' in plan:
        features.append('monarch-butterfly/' + plan['flag'])
    env = dict(os.environ, FFT_LAB_HEIGHT=str(plan['height']), FFT_SIZES=','.join(map(str, plan['sizes'])),
               RUSTFLAGS=flags)
    env.pop('CARGO_ENCODED_RUSTFLAGS', None)
    artifacts = subprocess.check_output(
        ['cargo', 'build', '--release', '--locked', '--bin', 'fft', '--features',
         ','.join(features), '--target-dir', str(target), '--message-format=json-render-diagnostics'],
        cwd=HARNESS, env=env, text=True)
    shutil.copy2(target / 'release/fft', binary)
    return plan_asm.probe(work, artifacts, plan['sizes'], flags, archive)


def collect(sizes, trials, meta, output, targets):
    plans = variants(sizes, meta['backend'])
    run = uuid4().hex
    started = datetime.now(timezone.utc).isoformat()
    builds = {key: dict(info, samples=[], assembly={}) for key, info in targets.items()}
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        binaries = {}
        for key, data in builds.items():
            for name, plan in plans.items():
                binary = work / f'{key}-{name}'
                binaries[key, name] = binary
                data['assembly'][name] = build(
                    work, ROOT / 'target/plan-lab' / key, binary, plan, meta['backend'],
                    data['rustflags'], work / f'{run}-{key}-{name}.s.gz')
        if fingerprint() != meta['source']:
            raise ValueError('source changed during compilation')
        for trial in range(trials):
            for key, name in schedule(binaries, trial):
                builds[key]['samples'].extend(measure(binaries[key, name], name, trial))
        doc = dict(schema=SCHEMA, run=run, started=started, metadata=meta, sizes=sizes,
                   variants=plans, trials=trials, targets=builds)
        validate(doc)
        for archive in work.glob('*.s.gz'):
            shutil.copy2(archive, output)
    path = output / f'lab-{run}.json'
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(doc, indent=2) + '\n')
    tmp.rename(path)
    print(path, flush=True)


def validate(doc):
    sizes, trials = doc['sizes'], doc['trials']
    if (doc['schema'] not in (1, SCHEMA) or doc['metadata']['backend'] not in BACKENDS
            or not 1 <= len(sizes) <= 20 or sizes != sorted(set(sizes))
            or not all(1 <= n <= 200 for n in sizes) or trials < 2 or trials % 2
            or doc['variants'] != variants(sizes, doc['metadata']['backend'])):
        raise ValueError('invalid lab manifest')
    if doc['schema'] == 1:
        return {'native': reusable_trials(doc['samples'], doc['variants'], trials)}
    targets = doc['targets']
    if 'native' not in targets or not set(targets).issubset(TARGETS):
        raise ValueError('invalid compiler targets')
    times = {}
    for key, data in targets.items():
        check_target(doc['metadata'], key, data['features'])
        if data['rustflags'] != TARGETS[key] or set(data['assembly']) != set(doc['variants']):
            raise ValueError('invalid target flags or assembly grid')
        for name, plan in doc['variants'].items():
            stats = data['assembly'][name]
            if set(stats) != set(plan_asm.symbols(plan['sizes'])):
                raise ValueError('incomplete assembly grid')
            for row in stats.values():
                if (set(row) != set(plan_asm.METRICS) or not row['instructions']
                        or any(type(v) is not int or v < 0 or v > row['instructions'] for v in row.values())):
                    raise ValueError('invalid instruction counts')
        times[key] = reusable_trials(data['samples'], doc['variants'], trials)
    return times


def results(doc):
    grid = validate(doc)
    for key, times in grid.items():
        yield from target_results(doc, key, times, grid['native'])


def target_results(doc, key, times, native):
    m = doc['metadata']
    data = doc.get('targets', {}).get(key, m)
    for name, plan in doc['variants'].items():
        h = plan['height']
        for n in plan['sizes']:
            w = n // h if h else None
            for p in ('f32', 'f64'):
                for d in ('forward', 'inverse'):
                    if 'study' in plan and not family_audit.is_target(
                            dict(m, study=plan['study']), n, p, d):
                        continue
                    ratios, drift, values, relative = [], [], [], []
                    vs_native, reference_vs_native = [], []
                    for t in range(1, doc['trials'] + 1):
                        ns, reference = times[name, n, p, d, t]
                        base, base_reference = times['production', n, p, d, t]
                        native_ns, native_reference = native[name, n, p, d, t]
                        vs_native.append(ns / native_ns)
                        reference_vs_native.append(reference / native_reference)
                        values.append(ns)
                        relative.append(ns / reference)
                        ratios.append(ns / base)
                        drift.append(reference / base_reference)
                    stats = data.get('assembly', {}).get(name, {}).get(f'probe_{n}_{p}_{d}', {})
                    yield dict(target=key, rustflags=data.get('rustflags', TARGETS[key]),
                               avx512f='avx512f' in data['features'], over_native=median(vs_native),
                               rustfft_over_native=median(reference_vs_native),
                               run=doc['run'], revision=m['revision'], source=m['source'],
                               machine=m['machine'], system=m['system'], rustc=m['rustc'].splitlines()[0],
                               cpu=m['cpu'], microarchitecture=m['microarchitecture'], backend=m['backend'],
                               size=n, precision=p, direction=d, candidate=name, height=h or None, width=w,
                               factor_sum_h=sum(factors(h)) if h else None,
                               factor_sum_w=sum(factors(w)) if w else None,
                               trials=len(values), median_ns=median(values), over_production=median(ratios),
                               over_rustfft=median(relative), reference_drift=median(drift),
                               faster=sum(r < 1 for r in ratios),
                               **{metric: stats.get(metric) for metric in plan_asm.METRICS})


def report(directory, sizes, output):
    seen, groups = set(), {}
    writer = None
    for path in sorted(directory.rglob('lab-*.json')):
        doc = json.loads(path.read_text())
        if doc['run'] in seen:
            raise ValueError(f'duplicate run in {path}')
        seen.add(doc['run'])
        m = doc['metadata']
        key = (m['revision'], m['source'], m['rustc'], m['system'], m['cpu'],
               m['microarchitecture'], m['backend'], tuple(m['features']))
        for row in results(doc):
            if row['size'] not in sizes:
                continue
            groups.setdefault((*key, row['target']), set()).add(row['size'])
            if writer is None:
                writer = csv.DictWriter(output, fieldnames=row)
                writer.writeheader()
            writer.writerow(row)
    if not writer:
        raise ValueError('no matching measurements')
    for (rev, source, rustc, system, cpu, arch, backend, _, target), covered in groups.items():
        missing = ','.join(map(str, sorted(set(sizes) - covered))) or 'none'
        print(rev[:8], source[:10], rustc.splitlines()[0], system, cpu, arch, backend, target,
              f'{len(covered)}/{len(sizes)} lengths, missing {missing}', file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='action', required=True)
    for action in ('list', 'run', 'report'):
        sub = commands.add_parser(action)
        sub.add_argument('--sizes', required=action == 'run', default='1-200')
        if action != 'list':
            sub.add_argument('directory', type=Path)
        if action != 'report':
            sub.add_argument('--backend', choices=BACKENDS, required=action == 'run', default='native')
        if action == 'run':
            sub.add_argument('--targets', nargs='+', choices=[*TARGETS, 'compare'], default=['native'],
                             help='compare selects compatible targets, or specify a list including native')
            sub.add_argument('--trials', type=int, default=6)
    args = parser.parse_args()
    try:
        sizes = sizes_from_spec(args.sizes)
        if not sizes:
            raise ValueError('empty size list')
        if args.action == 'list':
            for n in sizes:
                print(n, *variants([n], args.backend))
        elif args.action == 'report':
            report(args.directory, sizes, sys.stdout)
        else:
            if args.trials < 2 or args.trials % 2:
                raise ValueError('use an even number of trials >= 2')
            meta = metadata(args.backend)
            targets = profiles(meta, args.targets)
            for i in range(0, len(sizes), 20):
                collect(sizes[i:i + 20], args.trials, meta, args.directory, targets)
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
