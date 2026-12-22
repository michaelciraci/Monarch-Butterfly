"""Static counts for isolated FFT wrappers built against the measured Cargo artifacts."""
import gzip
import json
from pathlib import Path
import re
import subprocess

METRICS = ('instructions', 'stack_refs', 'calls', 'xmm', 'ymm', 'zmm', 'neon',
           'scalar_fp', 'packed_fp', 'shuffles')


def counts(body):
    """Count instructions mentioning each register class, including masked operations."""
    out = dict.fromkeys(METRICS, 0)
    for line in body.splitlines():
        line = line.split('//')[0].strip()
        if not line or not line[0].islower() or ':' in line.split()[0]:
            continue
        op = line.split()[0]
        out['instructions'] += 1
        out['stack_refs'] += bool(re.search(r'\([^)]*%[er]sp\b|\[sp\b', line))
        out['calls'] += op in ('call', 'callq', 'bl', 'blr')
        for reg in ('xmm', 'ymm', 'zmm'):
            out[reg] += '%' + reg in line
        vector = bool(re.search(r'\b[vq]\d+\b', line))
        out['neon'] += vector
        if re.match(r'^v?(?:add|sub|mul|div|sqrt|fn?m(?:add|sub)|max|min)', op):
            out['scalar_fp'] += op.endswith(('ss', 'sd'))
            out['packed_fp'] += op.endswith(('ps', 'pd'))
        if re.match(r'^f(?:add|sub|mul|div|mla|mls|madd|msub|neg|sqrt)', op):
            out['scalar_fp' if not vector else 'packed_fp'] += 1
        out['shuffles'] += bool(re.match(
            r'^v?(?:shuf|perm|unpck|blend|insert|extract|pshuf)|^(?:zip|uzp|trn|tbl|ext|dup)', op))
    return out


def summarize(asm, names, counter=counts):
    # LLVM can merge identical functions (e.g. forward and inverse at N=1).
    aliases = dict(re.findall(r'(?m)^\s*(?:\.set\s+)?_?(probe_\w+)\s*[,=]\s*_?(probe_\w+)', asm))
    bodies = {}
    current = None
    for line in asm.splitlines():
        label = re.match(r'^_?(probe_\w+):', line)
        if label:
            current = label[1]
            bodies[current] = []
        elif re.match(r'^\s*(?:\.cfi_endproc|\.size\s|\.?Lfunc_end\d+:|\.section\s|\.globl\s)', line):
            current = None
        elif current:
            bodies[current].append(line)
    stats = {}
    for name in names:
        symbol = aliases.get(name, name)
        row = counter('\n'.join(bodies.get(symbol, [])))
        if not row['instructions']:
            raise ValueError(f'missing assembly for {name}')
        stats[name] = row
    return stats


def symbols(sizes):
    return {f'probe_{n}_{p}_{direction}': (n, p, fn)
            for n in sizes for p in ('f32', 'f64')
            for direction, fn in [('forward', 'fft'), ('inverse', 'ifft')]}


def spill_slots(remarks):
    """LLVM frame slots, including saved registers. These are static sizes."""
    slots = {}
    current = None
    for line in remarks.splitlines():
        if line.startswith('note:'):
            current = None
        name = re.match(r"\s*Function: _?(probe_\w+)", line)
        if name:
            current = name[1]
            slots[current] = 0
        size = re.search(r"Type: Spill,.*Size: (\d+)", line)
        if current and size:
            slots[current] += int(size[1])
    return slots


def probe(work, artifacts, sizes, flags, archive, *, counter=counts, obj=None, stack=False):
    libs = {}
    for line in artifacts.splitlines():
        msg = json.loads(line)
        if msg['reason'] == 'compiler-artifact':
            for path in msg['filenames']:
                if path.endswith('.rlib'):
                    libs[msg['target']['name']] = Path(path)
    src = work / 'probe.rs'
    names = symbols(sizes)
    src.write_text(''.join(
        f'#[no_mangle] pub fn {name}(x: &[num_complex::Complex<{p}>; {n}], '
        f'y: &mut [num_complex::Complex<{p}>; {n}]) {{ monarch_butterfly::{fn}::<{n}, {p}>(x,y); }}\n'
        for name, (n, p, fn) in names.items()))
    cmd = ['rustc', '--edition=2021', '--crate-type=lib', '-C', 'opt-level=3', *flags.split()]
    for directory in sorted({p.parent for p in libs.values()}):
        cmd.extend(['-L', f'dependency={directory}'])
    for crate in ('monarch_butterfly', 'num_complex'):
        cmd.extend(['--extern', f'{crate}={libs[crate]}'])
    dest = work / 'probe.s'
    if obj is None:
        cmd.extend(['--emit=asm', '-o', str(dest)])
    else:
        cmd.append(f'--emit=asm={dest},obj={obj}')
    if stack:
        cmd.extend(['-C', 'remark=prolog-epilog stack-frame-layout'])
    result = subprocess.run([*cmd, str(src)], stderr=subprocess.PIPE if stack else None, text=True)
    if result.returncode and result.stderr:
        raise RuntimeError(result.stderr)
    result.check_returncode()
    asm = dest.read_text()
    stats = summarize(asm, names, counter)
    if stack:
        frames = re.findall(r"(\d+) stack bytes in function '_?(probe_\w+)'", result.stderr)
        for size, name in frames:
            stats[name]['stack_bytes'] = int(size)
        for name, size in spill_slots(result.stderr).items():
            if name in stats:
                stats[name]['spill_slot_bytes'] = size
        if not frames:
            raise ValueError('missing LLVM stack size remarks')
    with gzip.open(archive, 'wt') as f:
        f.write(asm)
    return stats
