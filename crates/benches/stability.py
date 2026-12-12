"""Repeat the focused scan in fresh processes, with and without CPU affinity."""
import csv
import io
import math
import os
import platform
from collections import defaultdict
from itertools import product
from statistics import median

from paired_scan import command

CASES = list(product((8, 64), ('f32', 'f64'), ('forward', 'inverse')))
FRAMES = [('value', pad, '', '') for pad in ('16', '32', '48', '64')]
BUFFERS = [('borrowed', '', '0', '0')]
for offset in ('16', '32', '48'):
    BUFFERS.extend([('borrowed', '', offset, '0'), ('borrowed', '', '0', offset)])


def read_samples(text, pinned):
    rows = list(csv.DictReader(io.StringIO(text)))
    expected = set(product(CASES, FRAMES + BUFFERS, range(1, 6)))
    for row in rows:
        case = int(row['size']), row['precision'], row['direction']
        layout = row['mode'], row['padding'], row['input_mod64'], row['output_mod64']
        key = case, layout, int(row['round'])
        ns = float(row['ns'])
        if key not in expected or not math.isfinite(ns) or ns <= 0:
            raise ValueError(f'invalid or duplicate sample: {row}')
        expected.remove(key)
        cpus = int(row['cpu_start']), int(row['cpu_end'])
        if pinned is not None and cpus != (pinned, pinned):
            raise ValueError(f'expected CPU {pinned}, got {cpus}')
    if expected:
        raise ValueError(f'missing {len(expected)} stability samples')
    return rows


def summarize(rows):
    samples = defaultdict(lambda: defaultdict(list))
    markers = defaultdict(lambda: defaultdict(list))
    for row in rows:
        case = row['implementation'], int(row['size']), row['precision'], row['direction'], row['affinity']
        layout = row['mode'], row['padding'], row['input_mod64'], row['output_mod64']
        samples[case][layout, row['launch']].append(float(row['ns']))
        if row['mode'] == 'value':
            markers[case][int(row['stack_mod4096']) % 64].append(float(row['ns']))
    print('Spreads are max/min. Within compares rounds, across compares process medians at fixed padding.')
    print('Frame and buffer compare layouts within one process. Each column reports the median spread.')
    print('Last column shows by-value medians in ns grouped by the stack marker modulo 64.')
    print('implementation   size type direction affinity within across frame buffer  marker=ns')
    launches = sorted({r['launch'] for r in rows})
    times = {}
    for key, runs in sorted(samples.items()):
        name, size, precision, direction, affinity = key
        frames = [[median(runs[f, i]) for f in FRAMES] for i in launches]
        buffers = [[median(runs[b, i]) for b in BUFFERS] for i in launches]
        within = median(max(v) / min(v) for (layout, _), v in runs.items() if layout in FRAMES)
        across = median(max(v) / min(v) for v in zip(*frames))
        frame = median(max(v) / min(v) for v in frames)
        buffer = median(max(v) / min(v) for v in buffers)
        offsets = ' '.join(f'{k}={median(v):.2f}' for k, v in sorted(markers[key].items()))
        print(f'{name:16} {size:4} {precision:4} {direction:9} {affinity:8} '
              f'{within:6.2f} {across:6.2f} {frame:5.2f} {buffer:6.2f}  {offsets}')
        times[key] = [median(v) for v in frames], [v[0] for v in buffers]
    print('\nPaired batched AVX+FMA / batched default. Below 1 favors AVX+FMA.')
    print('size type direction affinity value_median_across_frames borrowed_aligned')
    for key in sorted(times):
        name, *case = key
        if name != 'batched_avx_fma':
            continue
        left, right = times[key], times[('batched', *case)]
        ratios = [median(a / b for a, b in zip(x, y)) for x, y in zip(left, right)]
        print(*case, *(f'{x:.3f}' for x in ratios))


def run(binaries, output, env, launches):
    cpus = sorted(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else []
    placements = [('normal', None)]
    if cpus:
        placements.append(('pinned', cpus[0]))
    names = ['avx_fma', 'batched', 'batched_avx_fma']
    rows = []
    with output.open('w', newline='') as file:
        for launch in range(launches):
            for affinity, cpu in placements[::1 if launch % 2 == 0 else -1]:
                prefix = [] if cpu is None else ['taskset', '-c', str(cpu)]
                for name in names:
                    binary = binaries[name] / 'scan_001_020'
                    data = command([*prefix, str(binary), '--stability', str(launch)], env=env)
                    batch = [dict(implementation=name, affinity=affinity, launch=launch, **r)
                             for r in read_samples(data, cpu)]
                    if not rows:
                        writer = csv.DictWriter(file, fieldnames=batch[0].keys())
                        writer.writeheader()
                    writer.writerows(batch)
                    file.flush()
                    rows.extend(batch)
            names = names[1:] + names[:1]
    if platform.machine() not in ('x86_64', 'AMD64'):
        print('AVX is inactive on this architecture. These are control measurements.')
    if cpus:
        print(f'Allowed CPUs: {cpus}. Pinned CPU: {cpus[0]}.')
        print('Rounds with different starting and ending CPUs:',
              sum(r['cpu_start'] != r['cpu_end'] for r in rows), 'of', len(rows))
    else:
        print('CPU placement and pinning unavailable on this host.')
    summarize(rows)
