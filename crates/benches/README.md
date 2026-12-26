# Benchmarks

Run everything from the repository root. The Python scripts need no packages,
and `--help` lists their options.

## Quick checks

```sh
cargo bench                                 # 8, 21, 33, 64 and 192 against RustFFT
FFT_SIZES=21,33 cargo bench                 # up to 20 lengths of your choice
FFT_SIZES=21,33 cargo test --test accuracy  # compare their output with RustFFT
./scripts/all-sizes.sh test                 # accuracy of lengths 1 to 200, or `bench`
python3 -B crates/benches/quick.py --sizes 27,54,190-195
```

Ratios are Monarch time divided by RustFFT time, so below 1 Monarch is faster.

For lengths above 200, use the `staged` benchmark. It prints CSV:

```sh
FFT_SIZES=300,611,720 cargo run --release --manifest-path crates/benches/Cargo.toml --bin staged
```

## Compare two commits

[sweep.py](sweep.py) times this checkout against an earlier one. Use an idle
machine and commit your changes first.

```sh
export CARGO_BUILD_JOBS=1 RUSTFLAGS='-C target-cpu=native'
git worktree add --detach target/previous HEAD^1
python3 -B crates/benches/sweep.py --baseline target/previous --sizes 1-200 --output target/sweep/host
cd target/sweep
python3 -B ../../crates/benches/scorecard.py . --revision "$(git rev-parse HEAD)" --csv scores.csv
python3 -B ../../crates/benches/regressions.py . --revision "$(git rev-parse HEAD)" --baseline "$(git rev-parse HEAD^1)"
```

`scorecard.py` counts wins against RustFFT and `regressions.py` lists the lengths
that got slower. On x86 the sweep measures SSE2, AVX and AVX+FMA. Choose with
`--backends`. SSE2 is scored against RustFFT limited to SSE4.1.

To time on another machine, build with `--build TRIPLE` and that machine's CPU in
`RUSTFLAGS`. Copy the output there with `sweep.py`, `regressions.py` and
`scorecard.py`, and run `sweep.py --run`.

[replay.py](replay.py) repeats one batch of a sweep on x86 and keeps both
executables for inspection. [CI](../../.github/workflows/avx512.yml) runs the sweep
on hosted CPUs with AVX-512.
