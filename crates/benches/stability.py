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

CONTROLS = ('batched_avx_fma', 'square_public', 'square_inline', 'interleaved')
CASES = list(product((8, 64), ('f32', 'f64'), ('forward', 'inverse')))
FRAMES = [('value', pad, '', '') for pad in ('16', '32', '48', '64')]
BUFFERS = [('borrowed', '', '0', '0')]
for offset in ('16', '32', '48'):
    BUFFERS.extend([('borrowed', '', offset, '0'), ('borrowed', '', '0', offset)])


def read_samples(text, pinned, controls=False, extra=()):
    rows = list(csv.DictReader(io.StringIO(text)))
    expected = set(product(CASES, FRAMES + BUFFERS, range(1, 6)))
    for case in CASES:
        modes = ['rustfft', 'square', 'wide', 'narrow'] if controls and case[0] == 64 else ['rustfft']
        for mode in modes:
            expected.update((case, (mode, *layout[1:]), r) for layout in BUFFERS for r in range(1, 6))
    for case in product(extra, ('f32', 'f64'), ('forward', 'inverse')):
        modes = ['borrowed', 'rustfft']
        if controls and case[0] == 16:
            modes.append('square')
        if controls and case[0] in (32, 128):
            modes.append('rectangle')
        for mode in modes:
            expected.update((case, (mode, '', '0', '0'), r) for r in range(1, 6))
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
        if int(row['size']) not in (8, 64) or row['mode'] not in ('value', 'borrowed'):
            continue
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


def matched(rows, output):
    # Pair within each process and layout before aggregating across launches.
    samples = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for r in rows:
        if r['mode'] == 'value':
            continue
        case = r['implementation'], int(r['size']), r['precision'], r['direction'], r['affinity']
        key = r['launch'], int(r['input_mod64']), int(r['output_mod64'])
        samples[case][key][r['mode']].append(float(r['ns']))

    print('\nMatched immutable input, aligned buffers. Time ratios below 1 favor the numerator.')
    print('Wide and narrow use the prior batched kernel. On AVX only the first batch changes width.')
    print('implementation   size type direction  Monarch RustFFT  M/RustFFT  wide/M narrow/wide')
    displayed = 'pinned' if any(k[-1] == 'pinned' for k in samples) else 'normal'
    print(f'CPU placement = {displayed}')
    fields = ['implementation', 'size', 'precision', 'direction', 'affinity', 'input_mod64',
              'output_mod64', 'pairs', 'monarch_ns', 'rustfft_ns', 'monarch_over_rustfft',
              'monarch_wins', 'wide_over_monarch', 'narrow_over_wide', 'narrow_wins',
              'wide_ns', 'narrow_ns', 'wide_over_rustfft', 'narrow_over_rustfft']
    fields += ['square_ns', 'square_over_monarch', 'square_over_rustfft',
               'square_over_wide', 'square_over_narrow', 'square_wins_vs_rustfft']
    fields += ['rectangle_ns', 'rectangle_over_monarch', 'rectangle_over_rustfft',
               'rectangle_wins_vs_rustfft']
    direct = []
    aligned = defaultdict(dict)
    with output.open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(fields)
        for case, pairs in sorted(samples.items()):
            layouts = defaultdict(list)
            for (launch, a, b), data in pairs.items():
                trial = {mode: median(times) for mode, times in data.items()}
                layouts[a, b].append(trial)
                if case[-1] == displayed and a == b == 0:
                    aligned[case[1:4]].setdefault(case[0], {})[launch] = trial['borrowed']
            for (a, b), trials in sorted(layouts.items()):
                m = median(t['borrowed'] for t in trials)
                r = median(t['rustfft'] for t in trials)
                ratios = [t['borrowed'] / t['rustfft'] for t in trials]
                controls = [''] * 7
                if 'wide' in trials[0]:
                    wide = median(t['wide'] / t['borrowed'] for t in trials)
                    narrow = median(t['narrow'] / t['wide'] for t in trials)
                    controls = [wide, narrow, sum(t['narrow'] < t['wide'] for t in trials),
                                median(t['wide'] for t in trials), median(t['narrow'] for t in trials),
                                median(t['wide'] / t['rustfft'] for t in trials),
                                median(t['narrow'] / t['rustfft'] for t in trials)]
                square = [''] * 6
                rectangle = [''] * 4
                for kernel in ('square', 'rectangle'):
                    if kernel not in trials[0]:
                        continue
                    ns = median(t[kernel] for t in trials)
                    comparisons = [median(t[kernel] / t[mode] for t in trials)
                                   if mode in trials[0] else ''
                                   for mode in ('borrowed', 'rustfft', 'wide', 'narrow')]
                    wins = sum(t[kernel] < t['rustfft'] for t in trials)
                    if kernel == 'square':
                        square = [ns, *comparisons, wins]
                    else:
                        rectangle = [ns, *comparisons[:2], wins]
                    if case[-1] == displayed and a == b == 0:
                        direct.append((case, ns, m, r, comparisons, wins, len(trials)))
                writer.writerow([*case, a, b, len(trials), m, r, median(ratios),
                                 sum(x < 1 for x in ratios), *controls, *square, *rectangle])
                name, size, precision, direction, affinity = case
                if affinity == displayed and a == b == 0:
                    control = f'{wide:7.3f} {narrow:11.3f}' if 'wide' in trials[0] else '      -           -'
                    print(f'{name:16} {size:4} {precision:4} {direction:9} {m:8.2f} {r:7.2f} '
                          f'{median(ratios):10.3f} {control}')

    if direct:
        print('\nDirect interleaved FFTs, aligned buffers. Ratios are direct time divided by each control.')
        print('implementation   size type direction  direct  public RustFFT  /public /RustFFT  /wide /narrow  wins vs RustFFT')
        for (name, size, precision, direction, _), ns, m, r, ratios, wins, total in direct:
            values = ' '.join(f'{v:7.3f}' if v != '' else '      -' for v in ratios)
            print(f'{name:16} {size:4} {precision:4} {direction:9} {ns:7.2f} {m:7.2f} {r:7.2f} '
                  f'{values}  {wins}/{total}')

    comparisons = [
        ('square_public', 'batched_avx_fma', 'public/batch'),
        ('square_inline', 'square_public', 'inline/public'),
        ('square_inline', 'batched_avx_fma', 'inline/batch'),
        ('interleaved', 'square_public', 'new/public'),
        ('interleaved', 'square_inline', 'new/inline'),
        ('interleaved', 'interleaved_base', 'new/base'),
    ]
    available = [(a, b, label) for a, b, label in comparisons
                 if aligned and all(a in runs and b in runs for runs in aligned.values())]
    if available:
        print('\nPublic FFT, aligned buffers. Paired by launch across builds, lower is better.')
        print('Public and inline select squares. New selects all interleaved plans with selective inlining.')
        print('Check the unchanged fallback at 17.')
        print('size type direction', *(f'{label:>14}' for _, _, label in available))
        for (size, precision, direction), runs in sorted(aligned.items()):
            ratios = []
            for a, b, _ in available:
                if runs[a].keys() != runs[b].keys():
                    raise ValueError(f'unpaired launches at {size} {precision} {direction}')
                ratios.append(median(runs[a][i] / runs[b][i] for i in runs[a]))
            print(f'{size:4} {precision:4} {direction:9}', *(f'{v:14.3f}' for v in ratios))


def binary_sizes(binaries, output):
    print('\nFocused benchmark binaries including the direct controls and RustFFT.')
    print('implementation   file_bytes text_bytes')
    with output.open('w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['implementation', 'file_bytes', 'text_bytes'])
        for name in CONTROLS:
            if name not in binaries:
                continue
            binary = binaries[name] / 'scan_001_020'
            length = binary.stat().st_size
            text = ''
            if platform.system() == 'Linux':
                sections = command(['size', '-A', str(binary)]).splitlines()
                text = next(int(s.split()[1]) for s in sections if s.split()[:1] == ['.text'])
            elif platform.system() == 'Darwin':
                sections = command(['size', '-m', str(binary)]).splitlines()
                text = next(int(s.split()[2]) for s in sections if s.strip().startswith('Section __text:'))
            writer.writerow([name, length, text])
            print(f'{name:16} {length:10} {text:>10}')


def sweep(binaries, output, env, cpu):
    """Repeat a 4 KiB caller-frame sweep in reverse order within each process."""
    prefix = [] if cpu is None else ['taskset', '-c', str(cpu)]
    print('\n64 f32 forward, caller padding in 64-byte steps. Slowest marker in each pass.')
    with output.open('w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(['implementation', 'pass', 'padding', 'stack_mod4096', 'round',
                         'iterations', 'cpu_start', 'cpu_end', 'ns'])
        for name in ('batched', 'batched_avx_fma'):
            data = command([*prefix, str(binaries[name] / 'scan_001_020'), '--stack-sweep'], env=env)
            rows = list(csv.DictReader(io.StringIO(data)))
            pads = list(range(16, 4096, 64))
            if len(rows) != 2 * len(pads) * 5:
                raise ValueError('incomplete stack sweep')
            for index, order in enumerate((pads, pads[::-1])):
                samples = defaultdict(list)
                for i, (pad, rnd) in enumerate(product(order, range(1, 6))):
                    r = rows[index * len(order) * 5 + i]
                    ns, marker = float(r['ns']), int(r['stack_mod4096'])
                    if (int(r['padding']), int(r['round'])) != (pad, rnd) or not math.isfinite(ns) or ns <= 0:
                        raise ValueError(f'invalid stack sample: {r}')
                    if cpu is not None and (int(r['cpu_start']), int(r['cpu_end'])) != (cpu, cpu):
                        raise ValueError(f'sweep escaped CPU {cpu}')
                    samples[marker].append(ns)
                    writer.writerow([name, index + 1, pad, marker, rnd, r['iterations'],
                                     r['cpu_start'], r['cpu_end'], ns])
                times = {marker: median(values) for marker, values in samples.items()}
                slow = max(times, key=times.get)
                print(f'{name:16} pass {index+1}, {len(times)} markers, slowest {slow} '
                      f'at {times[slow]:.2f} ns, median {median(times.values()):.2f} ns')


def run(binaries, output, env, launches, sizes):
    cpus = sorted(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else []
    placements = [('normal', None)]
    if cpus:
        placements.append(('pinned', cpus[0]))
    names = ['candidate', 'avx_fma', 'batched', 'batched_avx_fma']
    names.extend(name for name in CONTROLS[1:] if name in binaries)
    if 'interleaved_base' in binaries:
        names.append('interleaved_base')
    supported = {16, 17, 24, 32, 36, 40, 44, 48, 60, 72, 80, 88, 96, 120, 128, 132, 144, 160, 176, 192}
    extra = sorted(set(sizes) & supported)
    binary_sizes(binaries, output.with_name('binary-sizes.csv'))
    rows = []
    with output.open('w', newline='') as file:
        for launch in range(launches):
            for affinity, cpu in placements[::1 if launch % 2 == 0 else -1]:
                prefix = [] if cpu is None else ['taskset', '-c', str(cpu)]
                for name in names:
                    binary = binaries[name] / 'scan_001_020'
                    data = command([*prefix, str(binary), '--stability', str(launch), *map(str, extra)], env=env)
                    batch = [dict(implementation=name, affinity=affinity, launch=launch, **r)
                             for r in read_samples(data, cpu, name in CONTROLS, extra)]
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
    matched(rows, output.with_name('matched.csv'))
    sweep(binaries, output.with_name('stack-sweep.csv'), env, cpus[0] if cpus else None)
    print()
    summarize(rows)
