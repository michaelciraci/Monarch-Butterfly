# Fast performance scan

`scan.py` measures Monarch's forward and inverse transforms in `f32` and `f64`.
It compiles sizes 1 through 200 in ten separate 20-size binaries, keeping peak
compiler memory below a single 200-size target. Each case runs for a short
calibrated interval, and the saved value is the median nanoseconds per transform.

Save a baseline before changing the implementation:

```sh
python3 crates/benches/scan.py run --output crates/benches/results/baseline.json
```

After the change, run the same scan and compare every size, precision, and
direction separately:

```sh
python3 crates/benches/scan.py run --output crates/benches/results/candidate.json
python3 crates/benches/scan.py compare crates/benches/results/baseline.json crates/benches/results/candidate.json
```

For a development loop, scan only affected sizes and compare them with the
saved full baseline. For example:

```sh
python3 crates/benches/scan.py run --sizes 31,62,81,93,124 --output crates/benches/results/quick-candidate.json
python3 crates/benches/scan.py compare crates/benches/results/baseline.json crates/benches/results/quick-candidate.json --sizes 31,62,81,93,124
```

The scan defaults to three 3 ms measurement rounds per case, after a 500 ms
warmup for each binary. The comparison flags any slowdown of at least 8% and
exits with status 1. Adjust these with `--budget-ms`, `--rounds`, and
`--threshold`. Both saved scans must use the same sizes, settings, host, and
compiler. `run` preserves existing result files unless `--overwrite` is passed.
Results in `crates/benches/results/` are ignored by Git.

Treat the scan as a fast screen. Rerun flagged sizes with `run --sizes`, then
compare the partial rerun against the full baseline using `compare --sizes`.
If the slowdown repeats, use the Criterion comparison bench before deciding
whether to keep the change.

```sh
python3 crates/benches/scan.py run --sizes 34,191 --output crates/benches/results/recheck.json
python3 crates/benches/scan.py compare crates/benches/results/baseline.json crates/benches/results/recheck.json --sizes 34,191
```

After accepting a change, save a new full baseline before starting the next
optimization. Keep the old file if you want a longer term comparison.

The first build of a shard can take much longer than the measurement; later
runs reuse Cargo's compiled artifacts.
