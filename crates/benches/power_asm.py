"""Isolated power-of-two codegen. Linux also reports ELF symbol sizes."""
import argparse
import json
import os
from pathlib import Path
import platform
import re
import subprocess
from tempfile import TemporaryDirectory

import plan_asm
from quick import POWERS, POWER_AUDIT, POWER_FEATURES, ROOT


def counts(body):
    stats = plan_asm.counts(body)
    # Static instruction sites only. An indexed address can execute many times.
    ops = [line.strip() for line in body.splitlines() if re.match(r'^\s*[a-z]', line)]
    stats['memory_sites'] = sum(bool(re.search(r'\([^)]*%|\[(?:sp|x\d+)', line))
                                and not line.startswith(('lea', 'nop')) for line in ops)
    stats['alternating_fma'] = sum(line.startswith(('vfmaddsub', 'vfmsubadd')) for line in ops)
    for name in ('memcpy', 'memset', 'memmove'):
        stats[name] = sum(name in line for line in ops)
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--power-audit', action='store_true')
    parser.add_argument('--target')
    parser.add_argument('--flags', default=os.environ.get('RUSTFLAGS', '-C target-cpu=native'))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    target = ['--target', args.target] if args.target else []
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        variants = POWER_AUDIT if args.power_audit else POWER_FEATURES
        for name, features in variants.items():
            artifacts = subprocess.check_output(
                ['cargo', 'build', '--release', '--locked', '--lib', *target, '--features',
                 ','.join(features), '--message-format=json-render-diagnostics'],
                cwd=ROOT, text=True, env=dict(os.environ, RUSTFLAGS=args.flags))
            obj = work / 'probe.o' if platform.system() == 'Linux' and not target else None
            stats = plan_asm.probe(work, artifacts, POWERS, ' '.join([args.flags, *target]),
                                   args.output / f'{name}.s.gz', counter=counts, obj=obj, stack=True)
            if obj:
                symbols = subprocess.check_output(['nm', '-S', '--defined-only', obj], text=True)
                sizes = {p[3]: int(p[1], 16) for line in symbols.splitlines()
                         if len(p := line.split()) == 4 and p[2] == 'T'}
                for key, row in stats.items():
                    row['code_bytes'] = sizes[key]
            (args.output / f'{name}.json').write_text(json.dumps(stats, indent=2) + '\n')


if __name__ == '__main__':
    main()
