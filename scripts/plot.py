# Usage:
#   scripts/all-sizes.sh bench --features fftw > m5.txt
#   uv run --with matplotlib,pandas scripts/plot.py m5.txt "Apple M5" assets/m5
import sys
from statistics import geometric_mean

import pandas as pd

source, title, output = sys.argv[1:]
columns = ["size", "type", "direction", "Monarch", "RustFFT", "FFTW"]
rows = pd.read_csv(source, sep=r"\s+", comment="#", names=columns, usecols=range(6))
rows = rows.query("type == 'f32' and direction == 'Forward'")
times = rows.groupby("size")[["Monarch", "RustFFT", "FFTW"]].median()
rustfft, fftw = (geometric_mean(times[library] / times.Monarch) for library in ["RustFFT", "FFTW"])
title += f": Monarch is {rustfft:.1f}x as fast as RustFFT and {fftw:.1f}x as fast as FFTW on average"
for suffix, log in ("", True), ("-linear", False):
    plot = times.plot(title=title, logy=log, xlabel="FFT length", ylabel="Forward f32 time (ns)", figsize=(10, 5))
    plot.figure.savefig(f"{output}{suffix}.png")
