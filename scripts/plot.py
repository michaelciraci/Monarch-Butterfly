# Usage:
#   scripts/all-sizes.sh --features fftw > m5.txt
#   uv run --with matplotlib,pandas scripts/plot.py m5.txt "Apple M5" assets/m5.svg
import sys

import numpy as np
import pandas as pd

source, machine, output = sys.argv[1:]
libraries = ["Monarch", "RustFFT", "FFTW"]
columns = ["size", "type", "direction", "Monarch", "RustFFT", "ratio", "FFTW"]
rows = pd.read_csv(source, sep=r"\s+", comment="#", names=columns, usecols=range(7))
rows = rows.query("type == 'f32' and direction == 'Forward'")
times = rows.groupby("size")[libraries].median()
relative = times.div(times.Monarch, axis=0)
# Geometric mean of the 25 nearest lengths
trend = np.exp(np.log(relative).rolling(25, center=True, min_periods=1).mean())

colors = ["#257de0", "#f47230", "#00b894"]
plot = trend.plot(
    title=f"{machine}: time relative to Monarch (lower is better)",
    color=colors,
    linewidth=3,
    xlabel="FFT length",
    xlim=(0, times.index.max() + 1),
    figsize=(10, 5),
)
for library, color in zip(libraries[1:], colors[1:]):
    plot.scatter(relative.index, relative[library], s=18, color=color, alpha=0.65, linewidths=0)
plot.set_ylim(0, relative.max().max() * 1.15)
plot.yaxis.set_major_formatter("{x:g}x")
plot.grid(axis="y", color="#ececec")
plot.spines[["top", "right"]].set_visible(False)
plot.legend(loc="upper left", ncols=3, frameon=False)
plot.figure.savefig(output)
