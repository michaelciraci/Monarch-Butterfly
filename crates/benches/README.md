# Benchmarking

Run `cargo bench` from the repository root. Use `FFT_SIZES=21,33 cargo bench`
to compare specific lengths. Run `FFT_SIZES=21,33 cargo test --test accuracy`
to check the same transforms against RustFFT.

[The Rust benchmark](../../benches/fft.rs) checks each output against RustFFT
and reports the median of three rounds, calibrated to at least 5 ms each.
Both libraries reuse the same 64-byte-aligned input and output buffers.
RustFFT uses automatic planning and `process_immutable_with_scratch`.
Planning, allocation and output checks are outside the timer. A ratio of
0.80 means Monarch took 20% less time. Local timings are a quick check.

## Composite FFT experiments through 16,384

Run the separate [composite benchmark](src/bin/composite.rs) from the repository root.

```sh
cargo test --locked --release --manifest-path crates/benches/Cargo.toml --bin composite --features monarch-butterfly/planner-audit-composite
cargo run --locked --release --manifest-path crates/benches/Cargo.toml --bin composite --features monarch-butterfly/planner-audit-composite > crates/benches/target/composite.csv
python3 -B -m unittest discover -s crates/benches/src/bin/composite
python3 crates/benches/src/bin/composite/report.py crates/benches/target/composite.csv
```

The [two-pass kernels](src/bin/composite/kernel.rs) use explicit factors A
and B from the catalogue with 201 ≤ A × B ≤ 16,384. The first pass writes B
transforms of length A into the output. The second pass reads complete
columns before overwriting them in natural bin order. Cooley–Tukey uses a
static root table. Good–Thomas permutes indices for coprime dimensions.
Public dispatch uses the staged engine at these lengths.

| CSV method | Execution |
|---|---|
| cooley-tukey, good-thomas | Original single-column loop using the public butterflies |
| blocked-… | Same first pass and butterflies, gathering and writing four neighboring columns per block |
| staged | [One pass per radix](../../src/interleaved/native/tiled/staged.rs) with factors computed from the length, reusing the output |

The experiment targets x86-64 and AArch64.

The catalogue samples 24 lengths including every power of two from 256
through 16,384. Each precision and direction tests 75 original shapes,
75 blocked shapes and 24 staged lengths. The release test requests a
256 KiB thread stack.
Each candidate checks a last-index impulse and seeded complex data against
RustFFT, with NaN-filled destinations and an immutable input check. These
tests do not measure peak stack use.

Set `FFT_TRIALS` to an even count (default 12, zero for validation only).
Each trial rotates the candidates and alternates which library runs first
in each pair. Setup is outside the timer. Each measurement doubles the
iteration count until a batch takes at least 3 ms. The report selects
the lowest median Monarch time per length, precision and direction and
reports the median paired time ratio against RustFFT. The second table
compares each blocked method against the original algorithm with the same
factor order. Staged uses the fastest original shape.
Ratios use matching trial numbers and then geometric means across cases.
These results estimate the best observed choices without training a planner.

The [staged benchmark](src/bin/staged.rs) times the generic engine alone.
It takes any product of the [radix kernels](../../src/interleaved/native/tiled/radix.rs),
which cover butterflies through 31 and most primes through 199. `FFT_SIZES`
selects up to 20 lengths when compiling, and lengths without a plan are
skipped. The test checks them against RustFFT on a 256 KiB stack.

```sh
FFT_SIZES=300,611,720 cargo test --release --manifest-path crates/benches/Cargo.toml --bin staged --features monarch-butterfly/planner-audit-composite
FFT_SIZES=300,611,720 cargo run --release --manifest-path crates/benches/Cargo.toml --bin staged --features monarch-butterfly/planner-audit-composite > crates/benches/target/staged.csv
```

[AVX-512 benchmarks](../../.github/workflows/avx512.yml) runs the composite
benchmark on hosted CPUs. Run it on other machines directly.

## Measuring whole plans

On x86 the sweep builds each backend with its own compiler flags, added after
`RUSTFLAGS`, and checks that they select it.

| Backend | Added flags |
|---|---|
| SSE2 | `-C target-cpu=x86-64` |
| AVX | `-C target-cpu=x86-64 -C target-feature=+avx` |
| AVX+FMA | none, so `RUSTFLAGS` must enable AVX and FMA |

The primary score compares Monarch SSE2 with RustFFT SSE4.1, both 128-bit.
Other backends use automatic RustFFT planning. Each x86 shard times both references
on the same SSE2 binary, keeping each Monarch timing paired with the
RustFFT timing from that launch. The paired revision comparison continues
to use the automatic runs for both revisions.

Use `scorecard.py --auto` for historical comparisons and shards without
SSE samples. Use `--sse` for the isolated SSE row.

## Focused checks

Run [quick.py](quick.py) on each machine. It measures the production planner against RustFFT.
Older experiments are gone from the code. Check out `d4c1102` (power-of-two
plans), `3b96639` or `ea7d039` to replay one, or `8315776` for Plan Lab. It needs Python 3.9 or later.

```sh
python3 -B crates/benches/quick.py
python3 -B crates/benches/quick.py --sizes 27,54,190,191
```

Each build covers up to 20 lengths. The default is four trials.

To time another x86 backend, set `RUSTFLAGS` to the flags [listed
above](#measuring-whole-plans). RustFFT selects its own backend at run time.
For SSE2 against SSE4.1 use
`RUSTFLAGS="-C target-cpu=x86-64" FFT_REFERENCE=sse cargo bench`.

RustFFT turns on `num-traits/std` in every benchmark and test, so these
never time a `no_std` build.

### Replay a regression

[replay.py](replay.py) times two checkouts in the original 20-length batch.

```sh
export RUSTFLAGS="-C target-cpu=native" CARGO_BUILD_JOBS=1
python3 -B crates/benches/replay.py "$CURRENT" "$BASELINE" \
  --backend avx_backend --sizes 121-140 --output target/replay-139
```

Compare current/previous with RustFFT drift and the count of trials over
5% slower. Inspect the binaries with `objdump -Cd` to check the code and
alignment in the timed batch.

### Const-generic mixed-radix schedule

Standalone AVX and AVX+FMA mixed transforms use the
[short-first kernel](../../src/interleaved/mixed/short_first.rs) when a
supported factor pair exists with at least four columns. The planner
overrides the factors at the lengths in `avx_height` and enables the kernel
for the SSE2 f32 lengths in `sse2_short`, both in [planner.rs](../../src/planner.rs).
Rader inner transforms and ARM retain their previous plans.

The [117-length experiment](https://github.com/michaelciraci/Monarch-Butterfly/actions/runs/50536227559)
compared this schedule with the previous planner. To reproduce the paired
analysis, use the scripts and instructions at commit `b85b2c6`.

### Large prime factors on x86-64

For a prime `p > 31`, all three x86-64 backends use
[Good-Thomas](../../src/kernels/good_thomas.rs) at `N = 2p`. A radix-2 butterfly pairs
inputs at `2j` and `(2j + p) mod N`. Two p-point transforms process their
sums and differences. Bin `k` selects branch `k mod 2` at frequency
`k mod p`, avoiding inter-stage twiddles.

The [packed composite kernel](../../src/interleaved/mixed/composite.rs)
handles `4 × p` on all x86-64 backends and `3 × p` on SSE2 f64.
The production sweep flags planner changes by length. For the Good-Thomas
promotion, compare the 14 lengths on SSE2, AVX and AVX+FMA in both
precisions and directions (168 cases). Treat ARM as a control.

To reproduce the [paired Good-Thomas experiment](https://github.com/michaelciraci/Monarch-Butterfly/actions/runs/50567120099),
use the scripts and instructions at commit `60ec484`. Use `ae19414` for
the previous composite and SSE2 validation study.

## Full sweeps

[sweep.py](sweep.py) compares two checkouts at all 200 lengths. Run it on
an idle machine for each architecture of interest.

```sh
export CARGO_BUILD_JOBS=1 RUSTFLAGS='-C target-cpu=native'
git worktree add --detach target/previous HEAD^1
python3 -B crates/benches/sweep.py --baseline target/previous --sizes 1-200 --output target/sweep/host
cd target/sweep
python3 -B ../../crates/benches/scorecard.py . --revision "$(git rev-parse HEAD)" --csv scores.csv --cases-csv score-cases.csv
python3 -B ../../crates/benches/regressions.py . --revision "$(git rev-parse HEAD)" --baseline "$(git rev-parse HEAD^1)"
```

Reports need clean checkouts and all 200 lengths. To combine machines, put
each `results.json` in its own directory under `target/sweep`. On x86, use
`--backends` to measure a subset of `sse2,avx,fma`.

To compile on one machine and time on another, name the target and the CPU
of the machine that will run it. Copy the output directory there with
`sweep.py`, `regressions.py` and `scorecard.py`. It needs only Python.

```sh
RUSTFLAGS='-C target-cpu=skylake' python3 -B crates/benches/sweep.py --baseline target/previous \
  --sizes 1-200 --build x86_64-apple-darwin --output target/built
python3 -B sweep.py --run built --output .
```

### AVX-512

[AVX-512 benchmarks](../../.github/workflows/avx512.yml) runs on pushes to
`convert-proc-macro-to-const-generics` that change the library or benchmarks.
Each of three hosted x86 runners measures the composite lengths, then sweeps
AVX+FMA against the previous push if the library changed. Native compiler
flags let LLVM use AVX-512 in that backend. Runners without AVX-512 stop with
a warning and measure nothing. Each runner reports on its own. Check
`cpu.txt` before comparing them.

### Reports

| File | Contents |
| --- | --- |
| `scores.csv` | Wins, losses and ties over 800 cases per backend |
| `score-cases.csv` | Median Monarch/RustFFT ratio for each case |
| `auto.csv`, `auto-cases.csv` | Same reports using unrestricted RustFFT throughout, from `scorecard.py --auto` |
| `regressions.csv` | Geometric mean time change against the control build |
| `regression-cases.csv` | Paired ratios and repeated slowdowns by case |

Each measured backend gets a row and needs all 800 cases.
The sweep compares the same backend in both builds using the current benchmark and lockfile.
It alternates launch order and pairs each trial before taking the median.
Paired builds cover up to 20 lengths at a time to limit compiler memory.

The report infers planner family changes. To identify kernel changes too,
add a commit trailer such as `FFT-Sizes: 18,27,45`. All sizes remain in the report.

The Python utilities here only run benchmarks and report results.
Run their tests with `python3 -B -m unittest discover -s crates/benches`.

## Public interleaved plans

### Factor selection

The power-of-two kernels use 2×4, 4×4, 8×4, 8×8 and 8×16 for lengths
8, 16, 32, 64 and 128. These use dedicated square or rectangular
transposes. Other SIMD plans use the same butterfly catalog for both axes.
The catalog covers 2 through 21, plus 23, 24, 28, 29 and 31. A factor
pair is eligible if its width can hold a complete four-column tile.
The first pass has no such lower bound. For a partial tile, the last load
ends on the right edge and the second pass skips duplicate samples.

For a candidate height `h` and width `w`, let `S(k)` be the sum of the
prime factors of `k`, counted with multiplicity. The fallback factorization minimizes

```
ceil(w / 4) * h * S(h) + ceil(h / 4) * w * S(w)
```

This estimates row operations for each pass, charging partial tiles as
full tiles. Ties favor fewer first-pass rows. The SIMD planner then
scores eligible native tiles with the smaller butterfly first. It accounts
for vector width, register pressure, transpose work and overlapping tiles.
AVX can use a 128-bit tile when the full width does not fit. If no native
tile qualifies, the planner keeps the fallback factorization.

For padded AVX and AVX+FMA f32 tiles with 9–15 columns, the first
pass loads two full eight-lane tiles. It writes only the unique prefix
of the first tile and all of the second, so each column is stored once.

### Column schedule and layouts

With two scalar lanes per vector, four simultaneous complex columns
consume four registers per row. The planner uses a single column for
heights above four when the height exceeds eight or the width exceeds
sixteen. For standalone SSE2 f64 transforms, it also uses a single column
for ordinary fallback passes with at least three rows. Native tiles and
Good-Thomas permutations retain priority. SSE2 f64 Rader uses the same
fallback with unrolled stores and separate inner calls for primes
61, 71, 73, 79, 89 and 97. Other Rader lengths keep the original pressure rule.
Both schedules use the same butterflies. The single-column
schedule gives LLVM independent lanes with only lane zero observable.
The tiled schedule transposes groups of four before the second pass.

For coprime dimensions, a two-row pass can use Good-Thomas when a vector
holds one complex number. Three-row passes use it unless the wider x86
backend targets AVX-512F, where strided permutation produced masked loads.
Widths 14, 15, 18, 20, 21, 24 and 28 use shared Good-Thomas butterflies
internally.

### Prime selection

For primes at least 17 with an interleaved inner length `m = N - 1`, the
planner chooses interleaved Rader when `m / 2 > 2 * S(m) + 1`. The left
side counts symmetric pairs in the direct odd kernel. The right side
estimates two FFTs plus a pointwise product per bin. Stable Rust cannot
pass an expression involving generic `N` as a const array size, so a
compile-time table maps eligible primes to concrete inner sizes.
The scalar fallback and generic split Rader retain their original rules.

Primes from 37 up that skip Rader use the [compact direct
kernel](../../src/kernels/cyclic.rs). It does the same arithmetic as the
symmetric butterfly but orders pairs and bins by powers of a primitive
root. Each coefficient then depends only on the sum of the two indices, so
`N - 1` cosines and sines replace two square tables that outgrow L1. With
AVX it also replaces Rader when `H * ceil(H / W) * W < c * m * S(m)`, where
`H = m / 2` and `W` counts lanes. `c` is 2.4 with FMA and 1.4 without, and
half as much again in f32 when `m` is not a multiple of four. It was fitted
to all primes from 37 to 199 on an Intel i7-9750H.

Primes 167, 173 and 179 have no fast transform of length `m`. On x86-64
without FMA they use Rader with the convolution zero-padded to 360 points,
in f32 and in f64 with AVX. The packed kernel below keeps 173 in f64.

On x86-64 and AArch64 SIMD backends, the f64 planner also selects Rader
when `N` is prime and `N - 1 = 4p` for a prime `p > 31`. Both inner FFTs
use the packed four-row kernel. Within the supported range this changes
149 and 173 in both directions, except with AVX+FMA, where the compact
direct kernel is faster (16 cases across four backends). Compare
these separately from the unchanged f32 controls in the production sweep.
The shared convolution never selects Rader recursively. Standalone
Good-Thomas selection is unchanged.

To reproduce the [paired inner FFT experiment](https://github.com/michaelciraci/Monarch-Butterfly/actions/runs/50572854095),
use the scripts and instructions at commit `d53b950`.
