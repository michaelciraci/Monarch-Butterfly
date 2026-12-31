# Usage:
#   export FFT_CSV=1
#   scripts/all-sizes.sh bench | grep , > rustfft.csv
#   scripts/all-sizes.sh fftw | grep , > fftw.csv
#   uv run --with matplotlib,pandas scripts/plot.py rustfft.csv fftw.csv "Apple M5" assets/m5
import sys
from statistics import geometric_mean

import pandas as pd

rustfft, fftw, title, output = sys.argv[1:]
times = pd.DataFrame()
speedups = []
for library, source in ("RustFFT", rustfft), ("FFTW", fftw):
    rows = pd.read_csv(source, names=["size", "type", "direction", "Monarch", library])
    run = rows.query("type == 'f32' and direction == 'forward'").groupby("size")[["Monarch", library]].median()
    speedups.append(f"{geometric_mean(run[library] / run.Monarch):.1f}x as fast as {library}")
    times = run.combine_first(times)

title += f": Monarch is {' and '.join(speedups)} on average"
for suffix, log in ("", True), ("-linear", False):
    plot = times[["Monarch", "RustFFT", "FFTW"]].plot(
        title=title, logy=log, xlabel="FFT length", ylabel="Forward f32 time (ns)", figsize=(10, 5)
    )
    plot.figure.savefig(f"{output}{suffix}.png")
