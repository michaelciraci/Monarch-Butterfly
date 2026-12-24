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
| block8, thin8 | Existing balanced and eight-row radix-8 power controls with a full split intermediate on the stack |

Use the feature above by itself so other power experiments do not change
the control implementations. The experiment targets x86-64 and AArch64.

The catalogue samples 24 lengths including every power of two from 256
through 16,384. Each precision and direction tests 75 original shapes,
75 blocked shapes, 14 power controls and 24 staged lengths. The release
test requests a 256 KiB thread stack for the output-reusing methods.
Power controls run in a separate test with the ordinary test thread stack.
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
factor order. Staged and the power controls use the fastest original shape.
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

The primary sweep compares forced Monarch SSE2 with RustFFT SSE4.1.
Both planners use 128-bit backends. Native compiler flags still apply,
so the comparison does not simulate an SSE2-only CPU. Other backends
use automatic RustFFT planning. Each x86 shard times both references
on the same SSE2 binary, keeping each Monarch timing paired with the
RustFFT timing from that launch. The paired revision comparison continues
to use the automatic runs for both revisions.

Use `scorecard.py --auto` for historical comparisons and shards without
SSE samples. Use `--sse` for the isolated SSE row. Forced SSE2 runs in
Plan Lab use SSE4.1.

### Power-of-two decomposition study

Run the seven powers from 256 through 16384 on native ARM64 or x86-64.
Use `--sizes 4096,8192` to time a subset. These audit builds
replace the staged engine at these lengths only.

```sh
python3 -B crates/benches/quick.py --powers --accuracy --trials 12 \
  --output target/scale-powers.json
python3 -B crates/benches/power_asm.py --output target/scale-assembly
```

| Build | Plan | Shape at 8192 |
|---|---|---|
| default | Split the address bits evenly, radix-8 stages (`block8` in the composite benchmark) | 128 × 64 |
| thin8 | Radix-8 first pass followed by long SIMD columns | 8 × 1024 |
| nozero | default with column scratch left uninitialized | 128 × 64 |
| thin8-nozero | thin8 with column scratch left uninitialized | 8 × 1024 |

Each plan loads the first butterfly in digit order, multiplies by cross
twiddles while transposing full SIMD tiles, and joins the second pass
directly into the output. Each pass reuses a column buffer. The two passes
share a split intermediate matrix. Residual stages use radix-2 or radix-4.

The first command records paired trials in `scale-powers.json`. Use each
`/ref` column to judge wins against RustFFT and `/default` for the paired
effect. The last ratio isolates zero initialization in thin8. Four trials
balance launch positions once. Accuracy uses broadband input per component
and the high-dynamic-range ramp by relative L2 error.

Optional `--perf` starts a separate process per case after timing and
stores raw Linux perf CSV for user-mode cycles, instructions and cache
events over 2048 transforms. Startup is included in the counters. On hosts
without perf, check `perf.unavailable`.

`scale-assembly/` contains compressed assembly and JSON per build for
isolated Monarch wrappers. Linux native probes include symbol bytes from
`nm`. LLVM reports stack frame bytes, excluding callees. Memory sites,
stack references, shuffles and references to memory routines are static
counts. Loop trips, indirect calls and cache behavior require separate
measurement. To inspect x86 code on an ARM host with the target installed,
pass `--target x86_64-unknown-linux-gnu --flags '-C target-cpu=x86-64-v3'`
to `power_asm.py`.

## FFT plan lab

Use [plan_lab.py](plan_lab.py) to compare alternative implementations on
one machine. The normal library has no lab dispatch. The benchmark enables
`plan-lab` and bakes `FFT_LAB_HEIGHT` into each binary. A missing or zero
height keeps production dispatch, one forces a direct row, and larger
heights force the first radix of a standalone two-pass transform. The
compiler rejects unsupported pairs. Internal convolution transforms keep
their usual plans.

```sh
python3 -B crates/benches/plan_lab.py list --sizes 9,11,24,88,110 --backend sse2
python3 -B crates/benches/plan_lab.py run target/lab --sizes 9,11,24 --backend native --trials 6
python3 -B crates/benches/plan_lab.py report target/lab --sizes 9,11,24 > target/lab.csv
```

Use `native` on ARM. On x86 use `sse2`, `avx` and `fma` in separate
runs on the same machine. These select Monarch's backend with
`target-cpu=native`. Forced SSE2 uses RustFFT SSE4.1. Other backends use automatic planning. Avoid concurrent
measurements or builds on that machine. Each invocation creates new files.
Keep the raw JSON outside disposable build directories for long-term use.

- `list` enumerates builds. The catalogue includes production for every
  length, direct rows where supported and 329 ordered factor pairs at 124
  lengths. For example, `mixed-8` at 88 means 8×11 and `mixed-11` means
  11×8. Width must be at least four. A forced pair uses the shared mixed
  kernel's tile and column choices. Production can use specialized paths.
- Some candidates can execute the same code as production.
  The lab does not yet enumerate all possible layouts or Rader inner plans.
- `run` builds all variants of a batch before measuring, rotates their
  starting order and reverses every other trial. Each binary checks both
  precisions and directions against RustFFT. Each completed batch of up
  to 20 lengths produces one atomic `lab-*.json` file with the source and
  lockfile hashes, revision, toolchain, CPU model, compiler's native CPU
  name, target features, variant manifest and per-launch measurements.
  A restricted host can report an unknown CPU brand. Keep run IDs separate
  when comparing machines.
- `report` reads the directory recursively, validates every trial grid,
  rejects duplicate run IDs and prints length coverage to stderr for each
  observed build, CPU and backend. Omit `--sizes` to check 1–200. Replay
  with the collecting revision when the catalogue or target rules change.
  CSV ratios are medians of paired timings. `over_production` below one
  favors the candidate. `over_rustfft` compares it with RustFFT, while
  `reference_drift` compares RustFFT in the two binaries. Filter by run,
  compiler target, length, precision and direction before ranking plans. Use repeated runs
  to confirm close results.

### Compare compiler targets

The local default is `--targets native`. Use `--targets compare` to build
the compatible targets below, then run them in alternating order on the
same host. A batch shares a run ID and trial numbers across compiler
targets. To narrow an experiment, pass a list containing `native`, for
example `--targets native native-no-avx512`.

| Target | Compiler options | Included by compare |
| --- | --- | --- |
| `native` | `-C target-cpu=native` | All hosts |
| `native-no-avx512` | Native plus `-C target-feature=-avx512f` | x86 hosts with AVX-512F enabled |
| `x86-64-v3` | `-C target-cpu=x86-64-v3` | x86 hosts supporting the features reported by rustc |
| `x86-64` | `-C target-cpu=x86-64` | x86 with the SSE2 or automatic backend |

```sh
python3 -B crates/benches/plan_lab.py run target/lab --backend fma --targets compare --sizes 9,11,24
python3 -B crates/benches/plan_lab.py report target/lab --sizes 9,11,24 > target/lab.csv
```

Keep the Monarch backend fixed when investigating compiler effects. For
example, `--backend fma` keeps the explicit AVX+FMA path available across
all three compatible targets. With `--backend native`, the backend itself
can change. Target flags also affect RustFFT, dependencies and any
feature-dependent planner choices. Inspect the host and per-target feature
lists in the JSON before attributing a difference to one instruction.

- `over_native` divides each candidate's time by its own native build in
  the same trial. Values below one favor the selected compiler target.
  `rustfft_over_native` shows the corresponding change in RustFFT.
- `over_production` compares the candidate with production **within** the
  same compiler target.
- Each build saves `RUN-TARGET-CANDIDATE.s.gz` alongside its JSON. The
  probes use the exact Cargo library artifacts, target flags and one
  isolated wrapper per size, precision and direction. The CSV counts
  static instructions, references through the stack pointer, calls,
  instructions mentioning XMM/YMM/ZMM or NEON registers, and approximate
  scalar/packed arithmetic and shuffle counts. Categories overlap.
  A stack reference can be ordinary storage. Callee instructions and loop
  trip counts are excluded. Inlining in the timed binary can differ.
  Inspect the assembly and use paired timings to assess performance.

Schema 2 stores flags, effective features, assembly statistics and samples
under each entry in `targets`. The reporter also reads schema 1 as native
with empty assembly columns.

### Offline mixed-radix evaluation

Collect a sample with competing factor pairs, then run [plan_eval.py](plan_eval.py)
directly on the raw Plan Lab archives. Use a fresh directory for each study.

```sh
sizes=18,24,30,32,36,42,45,48,54,60,64,72,88,96,100,110,112,144,190,200
python3 -B crates/benches/plan_lab.py run target/sample --backend native --sizes "$sizes" --trials 6
python3 -B crates/benches/plan_eval.py target/sample > target/by-length.csv
python3 -B crates/benches/plan_eval.py target/sample --holdout cpu > target/by-cpu.csv
```

Each case compares production with at least two forced mixed plans in one
run, compiler target, length, precision and direction. Direct rows
are excluded. Production measures the actual planner, including
special cases. The four-column baseline ranks all measured pairs by the
original four-column work formula, breaking ties by smaller height. It
doesn't enforce production eligibility rules.

The fitted selector adds two penalties to that formula. For an H×W pair,
let R and C be H and W rounded up to groups of four. Charge `pad` per
unused slot (16RC − HW) and `live` per first-pass row per column group
(HC). Try 0, 2 and 8 independently for each weight. Select the lowest
geometric mean time relative to production on the training cases.
Hold out all observations of each length in turn, or each CPU brand string
with `--holdout cpu`. A single group yields only the two baselines.
Use comparable revisions and check CPU names before pooling archives.

CSV rows show the selected plan, weights and paired median ratios.
`over_best` divides the selected plan's ratio to production by the
smallest such ratio including production. This optimistic comparison can
reward timing noise. Inspect trial wins (`faster`) and RustFFT drift
(`reference_drift`) before acting. The summary weights each case equally,
so more heavily sampled machines contribute more. The evaluator makes
no changes to dispatch.

## Focused checks

Run [quick.py](quick.py) on each machine. It measures the production planner against RustFFT, or with `--powers` the
[power-of-two plans](#power-of-two-decomposition-study). Older experiments
are gone from the code. Check out `3b96639` or `ea7d039` to replay one. It needs Python 3.9 or later.

```sh
python3 -B crates/benches/quick.py
python3 -B crates/benches/quick.py --sizes 27,54,190,191
```

Each build covers up to 20 lengths. The default is four trials.

On x86-64, use `simd-audit-sse2`, `simd-audit-avx` or `simd-audit-fma`
to benchmark a specific Monarch backend on a compatible host. RustFFT
selects its own backend automatically. For a separate SSE4.1 reference
use `FFT_REFERENCE=sse cargo bench --features simd-audit-sse2`.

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

On x86-64 and AArch64 SIMD backends, the f64 planner also selects Rader
when `N` is prime and `N - 1 = 4p` for a prime `p > 31`. Both inner FFTs
use the packed four-row kernel. Within the supported range this changes
149 and 173 in both directions (20 cases across five backends). Compare
these separately from the unchanged f32 controls in the production sweep.
The shared convolution never selects Rader recursively. Standalone
Good-Thomas selection is unchanged.

To reproduce the [paired inner FFT experiment](https://github.com/michaelciraci/Monarch-Butterfly/actions/runs/50572854095),
use the scripts and instructions at commit `d53b950`.
