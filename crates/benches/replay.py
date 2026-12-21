#!/usr/bin/env python3
"""Replay a single x86 sweep batch and retain both timed executables."""
import argparse
import json
import os
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

from regressions import IMPLEMENTATIONS, command, sizes_from_spec
from sweep import focused_comparison, prepare, run_group


def replay(current, baseline, backend, sizes, trials, output):
    flags = os.environ.get('RUSTFLAGS', '')
    cfg = command(['rustc', *flags.split(), '--print', 'cfg']).splitlines()
    required = {'target_arch="x86_64"', 'target_feature="avx"'}
    if backend == 'avx_fma':
        required.add('target_feature="fma"')
    if not required.issubset(cfg):
        raise ValueError(f'compiler target does not support {backend}')
    features = [IMPLEMENTATIONS[backend]]
    meta = dict(variants={backend: dict(feature=features[0], sizes=sizes)}, trials=trials,
                revision=command(['git', 'rev-parse', 'HEAD'], cwd=current),
                baseline=command(['git', 'rev-parse', 'HEAD'], cwd=baseline),
                rustc=command(['rustc', '-vV']), rustflags=flags, cfg=cfg)
    rows, previous = [], []
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        builds = {backend: (prepare(current, work / 'current'), features),
                  'previous_' + backend: (prepare(baseline, work / 'baseline'), features)}
        run_group(work, builds, sizes, trials, rows, previous)
        for binary in builds:
            shutil.copy2(work / binary, output / binary)
    document = dict(metadata=meta, reusable=rows, previous_reusable=previous)
    cases = list(focused_comparison(document))
    (output / 'results.json').write_text(json.dumps(document, indent=2) + '\n')
    print('size precision direction current/previous RustFFT_drift current/RustFFT trials>5%slower')
    for (_, n, precision, direction), ratios, slower in cases:
        print(f'{n:4d} {precision:9s} {direction:9s}', *(f'{x:15.3f}' for x in ratios),
              f'{slower}/{trials}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('current', type=Path)
    parser.add_argument('baseline', type=Path)
    parser.add_argument('--backend', choices=('avx_backend', 'avx_fma'), required=True)
    parser.add_argument('--sizes', required=True)
    parser.add_argument('--trials', type=int, default=8)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    sizes = sizes_from_spec(args.sizes)
    if len(sizes) > 20 or args.trials < 2:
        parser.error('use one batch of up to 20 sizes and at least two trials')
    replay(args.current.resolve(), args.baseline.resolve(), args.backend, sizes, args.trials, args.output)


if __name__ == '__main__':
    main()
