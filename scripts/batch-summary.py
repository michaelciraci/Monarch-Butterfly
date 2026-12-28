"""Summarize matched trials from one batch-sweep.sh invocation."""
import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import geometric_mean, median

directory = Path(sys.argv[1])
trials = range(int(sys.argv[2]))
cases = defaultdict(dict)
with (directory / "timings.csv").open() as src:
    for _, n, dtype, direction, batch, plan, width, trial, ns in csv.reader(src):
        case = (int(n), dtype, direction, int(batch), plan, int(width))
        if int(trial) in cases[case] or float(ns) <= 0:
            sys.exit(f"Invalid timing for {case}")
        cases[case][int(trial)] = float(ns)

if sum(k[4] == "current" for k in cases) != 8 * 2 * 2 * 13:
    sys.exit("Missing baseline cases")
groups = defaultdict(list)
with (directory / "comparison.csv").open("w", newline="") as dst:
    writer = csv.writer(dst)
    writer.writerow(["length", "precision", "direction", "batch", "plan", "transforms_per_group",
                     "median_ns_per_fft", "million_ffts_per_second", "median_time_ratio",
                     "min_ratio", "max_ratio", "wins", "trials"])
    for key, samples in sorted(cases.items()):
        n, dtype, direction, batch, plan, width = key
        base = cases[n, dtype, direction, batch, "current", 1]
        if samples.keys() != set(trials):
            sys.exit(f"Incomplete trials for {key}")
        ratios = [samples[i] / base[i] for i in trials]
        time = median(samples.values())
        writer.writerow([*key, time, round(1000 / time, 5), round(median(ratios), 5),
                         round(min(ratios), 5), round(max(ratios), 5),
                         sum(r < 1 for r in ratios) if plan != "current" else "", len(trials)])
        if batch >= 8 and plan != "current":
            groups[dtype, plan, width, n].append(median(ratios))

print("Time relative to the public batch loop. Lower is better. Packed excludes layout conversion.")
print("Geometric means of paired median ratios for both directions and batches of 8 or more.\n")
lengths = sorted({k[3] for k in groups})
print("| Type | Plan | Group", *lengths, "All |", sep=" | ")
print("|---|---|---:|" + "---:|" * (len(lengths) + 1))
for dtype, plan, width in sorted({k[:3] for k in groups}):
    rows = [groups[dtype, plan, width, n] for n in lengths]
    if any(len(row) != 16 for row in rows):
        sys.exit("Missing size or direction")
    means = [geometric_mean(row) for row in rows]
    values = " | ".join(f"{v:.3f}" for v in means + [geometric_mean(means)])
    print(f"| {dtype} | {plan} | {width} | {values} |")
