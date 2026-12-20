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
from sweep import HARNESS, ROOT, command, measure, reusable_trials, sizes_from_spec

SCHEMA = 1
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
             *(p for p in HARNESS.glob('*.py') if not p.name.startswith('test_')), *(ROOT / 'src').rglob('*.rs'), *(ROOT / 'benches').rglob('*.rs')]
    for path in sorted(files):
        digest.update(str(path.relative_to(ROOT)).encode() + b'\0' + path.read_bytes() + b'\0')
    return digest.hexdigest()


def metadata(backend):
    cfg = command(['rustc', '-C', 'target-cpu=native', '--print', 'cfg'])
    features = sorted(re.findall(r'target_feature="([^"]+)"', cfg))
    machine = platform.machine()
    if backend != 'native' and (machine != 'x86_64' or backend not in features
                                or (backend == 'fma' and 'avx' not in features)):
        raise ValueError(f'{backend} unavailable on this host')
    cpus = command(['rustc', '--print', 'target-cpus'])
    native = re.search(r'\(currently ([^)]+)\)', cpus)
    return dict(machine=machine, system=platform.system(), platform=platform.platform(),
                cpu=cpu_model(), microarchitecture=native[1] if native else 'unknown',
                backend=backend, features=features, rustflags='-C target-cpu=native',
                rustc=command(['rustc', '-vV']), revision=command(['git', 'rev-parse', 'HEAD'], cwd=ROOT),
                dirty=bool(command(['git', 'status', '--porcelain'], cwd=ROOT)), source=fingerprint(),
                lock=hashlib.sha256((HARNESS / 'Cargo.lock').read_bytes()).hexdigest(),
                ci_run=os.getenv('GITHUB_RUN_ID'), ci_job=os.getenv('GITHUB_JOB'))


def build(work, target, name, plan, meta):
    features = ['monarch-butterfly/plan-lab']
    if meta['backend'] != 'native':
        features.append('monarch-butterfly/simd-audit-' + meta['backend'])
    if 'flag' in plan:
        features.append('monarch-butterfly/' + plan['flag'])
    env = dict(os.environ, FFT_LAB_HEIGHT=str(plan['height']), FFT_SIZES=','.join(map(str, plan['sizes'])),
               RUSTFLAGS=meta['rustflags'])
    env.pop('CARGO_ENCODED_RUSTFLAGS', None)
    subprocess.run(['cargo', 'build', '--release', '--locked', '--bin', 'fft', '--features',
                    ','.join(features), '--target-dir', str(target)], cwd=HARNESS, env=env, check=True)
    shutil.copy2(target / 'release/fft', work / name)


def collect(sizes, trials, meta, output):
    plans = variants(sizes, meta['backend'])
    samples = []
    run = uuid4().hex
    started = datetime.now(timezone.utc).isoformat()
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name, plan in plans.items():
            build(work, ROOT / 'target/plan-lab' / meta['backend'], name, plan, meta)
        if fingerprint() != meta['source']:
            raise ValueError('source changed during compilation')
        for trial in range(trials):
            for name in schedule(plans, trial):
                samples.extend(measure(work / name, name, trial))
    doc = dict(schema=SCHEMA, run=run, started=started, metadata=meta, sizes=sizes,
               variants=plans, trials=trials, samples=samples)
    validate(doc)
    output.mkdir(parents=True, exist_ok=True)
    path = output / f'lab-{run}.json'
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(doc, indent=2) + '\n')
    tmp.rename(path)
    print(path, flush=True)


def validate(doc):
    sizes, trials = doc['sizes'], doc['trials']
    if (doc['schema'] != SCHEMA or doc['metadata']['backend'] not in BACKENDS
            or not 1 <= len(sizes) <= 20 or sizes != sorted(set(sizes))
            or not all(1 <= n <= 200 for n in sizes) or trials < 2 or trials % 2
            or doc['variants'] != variants(sizes, doc['metadata']['backend'])):
        raise ValueError('invalid lab manifest')
    return reusable_trials(doc['samples'], doc['variants'], trials)


def results(doc):
    times = validate(doc)
    m = doc['metadata']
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
                    for t in range(1, doc['trials'] + 1):
                        ns, reference = times[name, n, p, d, t]
                        base, base_reference = times['production', n, p, d, t]
                        values.append(ns)
                        relative.append(ns / reference)
                        ratios.append(ns / base)
                        drift.append(reference / base_reference)
                    yield dict(run=doc['run'], revision=m['revision'], source=m['source'],
                               machine=m['machine'], system=m['system'], rustc=m['rustc'].splitlines()[0],
                               cpu=m['cpu'], microarchitecture=m['microarchitecture'], backend=m['backend'],
                               size=n, precision=p, direction=d, candidate=name, height=h or None, width=w,
                               factor_sum_h=sum(factors(h)) if h else None,
                               factor_sum_w=sum(factors(w)) if w else None,
                               trials=len(values), median_ns=median(values), over_production=median(ratios),
                               over_rustfft=median(relative), reference_drift=median(drift), faster=sum(r < 1 for r in ratios))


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
        covered = groups.setdefault(key, set())
        for row in results(doc):
            if row['size'] not in sizes:
                continue
            covered.add(row['size'])
            if writer is None:
                writer = csv.DictWriter(output, fieldnames=row)
                writer.writeheader()
            writer.writerow(row)
    if not writer:
        raise ValueError('no matching measurements')
    for (rev, source, rustc, system, cpu, arch, backend, _), covered in groups.items():
        missing = ','.join(map(str, sorted(set(sizes) - covered))) or 'none'
        print(rev[:8], source[:10], rustc.splitlines()[0], system, cpu, arch, backend,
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
            for i in range(0, len(sizes), 20):
                collect(sizes[i:i + 20], args.trials, meta, args.directory)
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
