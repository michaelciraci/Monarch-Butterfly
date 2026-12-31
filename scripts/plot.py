# FFT_TRIAL=0 scripts/all-sizes.sh bench | grep , > m5.csv
# uv run --with matplotlib,pandas scripts/plot.py m5.csv "Apple M5" assets/m5.png
import sys
from statistics import geometric_mean

import pandas as pd

source, title, output = sys.argv[1:]
rows = pd.read_csv(source, names=["size", "type", "direction", "Monarch", "RustFFT"])
times = rows.query("type == 'f32' and direction == 'forward'").groupby("size")[["Monarch", "RustFFT"]].median()
speedup = geometric_mean(times.RustFFT / times.Monarch)
title += f": Monarch is {speedup:.1f}x as fast on average"
plot = times.plot(title=title, logy=True, xlabel="FFT length", ylabel="Forward f32 time (ns)", figsize=(10, 5))
plot.figure.savefig(output)
