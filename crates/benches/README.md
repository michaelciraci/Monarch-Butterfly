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
Public dispatch is unchanged.

| CSV method | Execution |
|---|---|
| cooley-tukey, good-thomas | Original single-column loop using the public butterflies |
| blocked-… | Same first pass and butterflies, gathering and writing four neighboring columns per block |
| batch-… | Both passes run [independent transforms in native SIMD lanes](../../src/interleaved/native/tiled/batch.rs), storing only live lanes in partial groups |
| simd-… | Same leaves as batch, reading and writing the matrix directly, with contiguous twiddles, SIMD tile transposes and split values between passes. Covers 480, 960, 1440, 1536 and the powers |
| block8, thin8 | Existing balanced and eight-row radix-8 power controls with a full split intermediate on the stack |

The SIMD catalogue uses the shared butterfly kernels, two small factors
for wider composite leaves, and Rader for 37, 67 and 101. Extend the
batch dispatch when adding a dimension outside the butterfly catalogue.
Use the feature above by itself so other power experiments do not change
the control implementations. The experiment targets x86-64 and AArch64.

The catalogue samples 24 lengths including every power of two from 256
through 16,384. Each precision and direction tests 75 original shapes,
75 blocked shapes, 75 SIMD shapes, 14 power controls and 24 simd layout
shapes. The release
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
compares each blocked, batch or simd method against the original algorithm with
the same factor order. The power controls use the fastest original shape.
Ratios use matching trial numbers and then geometric means across cases.
These results estimate the best observed choices without training a planner.

The [blocks benchmark](src/bin/blocks.rs) times the parts of the simd
layout: each batched block, each pass alone and the complete transform.
Use it to find which part makes a length slow.

```sh
cargo run --locked --release --manifest-path crates/benches/Cargo.toml --bin blocks --features monarch-butterfly/planner-audit-composite > crates/benches/target/blocks.csv
```

`FFT_PART=block` limits it to one part, and `FFT_TRIALS` works as above.
RustFFT computes the same batch for `block` and the complete length for
the other parts. Judge changes by `both`. Isolated passes can mislead.

[Composite FFT experiments](../../.github/workflows/composite.yml) runs
three independent Linux x86 jobs and one Linux ARM job. Hosted jobs can
receive identical CPUs. Check each artifact's `cpu.txt` before grouping
results by model. Artifacts also include trials, compiler configuration,
build statistics and the report.

## Measuring whole plans

The primary sweep compares forced Monarch SSE2 with RustFFT SSE4.1.
Both planners use 128-bit backends. Native compiler flags still apply,
so the comparison does not simulate an SSE2-only CPU. Other backends
use automatic RustFFT planning. Each x86 shard times both references
on the same SSE2 binary, keeping each Monarch timing paired with the
RustFFT timing from that launch. The paired revision comparison continues
to use the automatic runs for both revisions.

Use `scorecard.py --auto` for historical comparisons and shards without
SSE samples. Use `--sse` for the isolated SSE row. Forced SSE2 jobs in
Quick, Family Audit and Plan Lab use SSE4.1. Archived Quick files with only `references.auto` still
replay against their original reference.

### Power-of-two decomposition study

Run the seven powers from 256 through 16384 on native ARM64 or x86-64.
Use `--sizes 4096,8192` to time a subset. These audit builds leave the
public size range at 1–200.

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

The scaling job records paired trials in `scale-powers.json`. Use each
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

### Focused plan headroom

The focused workflow uploads **plan-headroom**. Reproduce it from the
quick artifacts of one run with

```sh
python3 -B crates/benches/headroom.py target/quick-RUN --csv target/headroom.csv
```

Each row compares candidates from a single job, length, direction and
precision. The best observed plan minimizes median paired Monarch time
relative to production. The last column counts cases where any variant
beats its own RustFFT reference. These two choices can differ when the
reference drifts. Check the CSV for reference drift and individual
slowdowns. Replicas count as separate measurements.

The offline selector groups observations by study, backend, inferred
production family, precision and direction. It estimates relative cost
from the geometric mean of per-length median ratios. It retains production
unless at least two other lengths predict a saving above 3%. This margin
is an experimental parameter. No measurements from the test length enter
the estimate. With multiple CPU models the second evaluation excludes
both the test length and all measurements from the test CPU model.
For direct prime transforms the additional scaled model fits the ratio
after dividing by `M log2(M) / N²`, where M is the padded FFT length.
It restores this factor for the unseen length. Rader cases retain their
own family estimates. This measures selection among the available binaries. Historical
size-specific overrides inside those binaries can still affect results.

### Family experiments

From the repository root on AArch64, run

```sh
export CARGO_BUILD_JOBS=1 RUSTFLAGS='-C target-cpu=native'
python3 -B crates/benches/quick.py --tiles neon --accuracy --trials 8 --output target/tiles.json
```

On x86-64 substitute `sse2`, `avx` or `fma` for `neon` on a suitable
host. These are benchmark features. Normal builds keep existing plans.

* **Tiles** covers all 19 primes from 97 through 192. The natural-order
  Bluestein control and both grouped variants use identical chirps,
  precision and the smallest of 256, 320 and 384 that fits the linear
  convolution. Grouped execution keeps four adjacent frequencies together
  through the product and first inverse pass. It reuses the input work
  array. The reversed variant swaps the two factors. At 256 both factors
  are 16. Compare both with production, which can already use Rader.
  Without a custom sample, CI then runs `--future-tiles` on all primes
  from 201 through 240 with 448 and 480 as additional padding choices.
  The headroom report keeps the entire larger range out of training.
  Pass the same backend to both commands when reproducing this locally.

### Scaling check

The opt-in `planner-audit-extended` build exercises lengths 201–256.
The default API and five-backend scorecard still cover 1–200. On pushes,
the focused workflow runs these lengths separately on native x86 and
Linux ARM. Reproduce locally with

```sh
for sizes in 201-220 221-240 241-256; do
  python3 -B crates/benches/quick.py --extended --sizes "$sizes" --accuracy \
    --trials 4 --output "target/scale-$sizes.json"
done
```

This range tests existing dispatch beyond the original tuning sample.
Keep its scores separate because the larger build changes static table
bounds. Extending further requires revisiting the stage and prime limits.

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
- The radix3 and blocked studies supply additional builds.
  Their control cases stay in the raw data. The CSV includes only their
  target cases. Some candidates can execute the same code as production.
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
run, compiler target, length, precision and direction. Direct and focused
variants are excluded. Production measures the actual planner, including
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

### Automatic cost model calibration

[FFT cost model calibration](../../.github/workflows/calibration.yml)
runs on pushes to `convert-proc-macro-to-const-generics` that change the
calibration or Plan Lab workflows, the evaluator or its tests, or the
Plan Lab collection or assembly scripts. Library-only pushes do not
start calibration.

On the first run, Plan Lab measures the 20 lengths above with six trials
and native compiler flags. Each of two Linux x86 runners measures SSE2,
AVX and FMA. Linux ARM and Apple Silicon each measure the native backend.
This gives eight sets of timings. Hosted runners may share a CPU model.

The run summary links to the measurement run and shows both holdouts.
Download `calibration-reports-*` for coverage, candidate timings and
by-size and by-cpu reports. The measurement run keeps the eight raw
JSON files in `calibration-data-*` and assembly in `plan-lab-*`.

Evaluator-only changes reuse the latest unexpired matching data on this
branch. Changes to the library, harness or either workflow invalidate
reuse at the next calibration. Replays use the original machines and
toolchains. To collect again with a newer toolchain or different hosts,
select `refresh` on manual dispatch when the workflow is available on
the default branch.

### Manual workflow

The **FFT plan lab** workflow defaults to `compare` with sizes 9, 11
and 24. Select `native` for a shorter run. It runs two independent Linux x86 jobs
and one each on Linux ARM and Apple Silicon. Hosted x86 jobs can land on
the same CPU model. Check coverage before drawing conclusions about
microarchitectures. Start with a small selection to gauge build times.
Download and archive the artifacts before they expire.

```sh
gh run download RUN_ID -p 'plan-lab-*' -D target/lab-RUN_ID
python3 -B crates/benches/plan_lab.py report target/lab-RUN_ID > target/lab-RUN_ID.csv
```

## Focused checks

The **Focused FFT benchmarks** workflow runs on Linux x86 and ARM.
It measures the production planner against RustFFT and the open experiments
below. Settled experiments were removed after `ea7d039`. Check out that
commit to replay one. Each job records raw trials, CPU details and target features. Use Python
3.9 or later to run the same checks locally.

```sh
python3 -B crates/benches/quick.py
python3 -B crates/benches/quick.py --sizes 27,54,190,191
python3 -B crates/benches/quick.py --rader-inner --output target/rader-inner.json
```

Each build covers up to 20 lengths. The default is four trials.
The Rader check pairs primes with their standalone inner FFTs.
On AArch64, the production Rader convolution calls separate functions for
its inner forward and inverse FFTs. The focused check measures that build once
per trial. On x86-64 it also builds with `planner-audit-outline` to test
separate calls. Launch order alternates each trial on x86-64.
The median paired `outlined/default` ratio measures
the change, with values below one favoring separate calls.
AVX and AVX+FMA already use separate calls at 89 and 113 for f32,
163 for f64, and 193 for both precisions. In these cases
`outlined/default` measures build and timing variation. Use the paired
production sweep to evaluate each promotion.
Compare CPU models before interpreting differences across runs.

On x86-64, use `simd-audit-sse2`, `simd-audit-avx` or `simd-audit-fma`
to benchmark a specific Monarch backend on a compatible host. RustFFT
selects its own backend automatically. For a separate SSE4.1 reference
use `FFT_REFERENCE=sse cargo bench --features simd-audit-sse2`.

### Large prime convolutions

The focused jobs compare production, zero-padded Rader at 360 and 384,
and fused Bluestein at 384. SSE2 and AVX each run on two runners. Run on a compatible backend from `avx`,
`fma`, `sse2` and `neon`.

```sh
RUSTFLAGS="-C target-cpu=native" python3 -B crates/benches/quick.py \
  --convolution neon --accuracy --trials 8 --output target/convolution-neon.json
```

Rader permutes the nonzero indices using a generator modulo the prime.
Zero-padding its two length N−1 operands to at least 2N−3 gives a linear
convolution. Adding the final N−2 samples back into the first period
recovers the cyclic result. The fixed kernel is normalized in f64 before
rounding. The features are `planner-audit-linear-rader` and
`planner-audit-linear-rader-384`. Compare `rader384/rader360` for the
inner length and `rader384/fused` for the algorithms at the same length.
Check each against production and RustFFT separately.

### Bluestein experiments

The earlier Bluestein-only comparison remains available manually.

```sh
RUSTFLAGS="-C target-cpu=native" python3 -B crates/benches/quick.py \
  --bluestein neon --accuracy --trials 8 --output target/blue-neon.json
```

| Variant | Cargo feature | Computation |
|---|---|---|
| default | No planner override | Production direct butterfly or packed Rader (173 f64) |
| pad360 | `planner-audit-padded` | Historical smooth convolution from ed15023 |
| pad384 | `planner-audit-padded-384` | Same algorithm with a 384-point inner FFT |
| fused | `planner-audit-padded-fused` | 384 with pre-rounded coefficients and chirp multiplication during input and output copies |

Only 167, 173 and 179 change, in both directions and precisions.
The 360 and 384 lengths are internal. The public limit remains 200.
The two longer feature names enable their prerequisites automatically.
Other sizes passed through `--sizes` serve as unchanged controls.
Ratios below one favor the numerator. Use `pad384/pad360` to measure
the effect of convolution length and `fused/pad384` for the combined
copy and coefficient changes. Check `/default` and `/ref` separately
to compare with production and the selected RustFFT planner.

### Separate Rader inner calls

Run on a host with AVX, FMA and SSE4.1. Each binary checks its output before timing.

```sh
for backend in avx fma sse2; do
  RUSTFLAGS="-C target-cpu=native" python3 -B crates/benches/quick.py \
    --diagnose "$backend" --accuracy --trials 8 --output "target/diagnose-$backend.json"
done
```

An outlined/default ratio below one favors separate inner FFT functions.
The best choice varies between AMD and Intel at some primes, so compare
CPU models before promoting a length. Standalone inner lengths measure
drift and cannot be subtracted from prime timings to isolate overhead.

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

### Rader spectrum checks

AVX and AVX+FMA precompute the normalized f32 spectrum. SSE2 and NEON
convert the f64 coefficients during multiplication. The two samples cover
the primes most recently promoted on AVX and their inner FFTs.

```sh
for study in rader rader-large; do
  python3 -B crates/benches/quick.py --f32-study "$study" --backend sse2 \
    --accuracy --trials 8 --output "target/$study-sse2.json"
done
```

Use `--backend neon` on ARM. `typed/default` below one favors precomputation.

### Paired planner experiments

On a matching branch push, **Focused FFT benchmarks** runs two paired
comparisons. Production sweeps use no planner audit features.

| Study | Before | After | Targets |
| --- | --- | --- | --- |
| `radix3` | Production | Two independent multiply-adds for the non-DC outputs of the mixed radix-3 butterfly | 14 mixed lengths with largest prime factor 3 |
| `blocked` | Production | Group the direct prime coefficient tables by two SIMD vectors of frequencies, then input pair | Standalone direct primes from 53 through 200 |

The `radix3` feature affects the shared butterfly wherever called. The
study samples standalone transforms and keeps the factor plans unchanged.

Each study runs on two x86 runners, which can have the same CPU model.
Both studies run on SSE2, AVX and AVX+FMA on each x86 host and once on
native Linux ARM.
Run portable checks on Apple Silicon with `native`. Use a machine that
supports the selected instructions. Replay older studies at their measured
commit. Use `0bbf551` for the six-study matrix that included the retired
`small` and `product` baselines.

```sh
export CARGO_BUILD_JOBS=1
export RUSTFLAGS="-C target-cpu=native"
python3 -B crates/benches/family_audit.py radix3 native target/radix3
python3 -B crates/benches/family_audit.py blocked native target/blocked
```

The harness checks candidate accuracy against RustFFT, builds both binaries,
then alternates launch order over six paired trials. It checks both precisions
and directions. Each `family-<study>-<host>-<replica>` artifact records the
CPU and Rust target features. Backend directories contain `samples.json`,
`cases.csv` and `report.md`. To regenerate the CSV and summary from a
downloaded artifact at the measured revision, run e.g.

```sh
python3 -B crates/benches/family_audit.py blocked sse2 family-blocked-x86-1/sse2 --replay
```

Time changes are geometric means of per-case median candidate/default
ratios. Wins compare each build with its own paired RustFFT timings. Check
reference drift, losses and consistent slowdowns separately from controls.
Packed Rader at 149 and 173 f64 is a control
in the direct-prime study. Compare repeated runs separately and keep
experimental wins out of the production scorecard.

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

## Full CI reports

On normal pushes to `convert-proc-macro-to-const-generics`, **Optimization
sweeps** runs a full comparison against the first parent for each first-parent
commit changing `src/` or `Cargo.toml`. Automatic runs prefix artifacts with
the commit SHA. On branch creation or a history rewrite, only the tip is
checked for library changes.

The **Full backend scorecard** workflow also runs manually on Apple
Silicon, Linux ARM and Linux x86. Open the job summary for results or
download the `backend-scorecard` artifact.

Each platform runs four jobs covering 50 lengths each. Every job benchmarks
both builds on the same runner. To limit compiler memory, paired builds
cover 10 lengths at a time on macOS and up to 20 on Linux. The report
combines all four jobs and requires all 800 cases per backend.

| File | Contents |
| --- | --- |
| `reusable.csv` | Wins, losses and ties over 800 cases per backend |
| `reusable-cases.csv` | Median Monarch/RustFFT ratio for each case |
| `auto.csv`, `auto-cases.csv` | Same reports using unrestricted RustFFT throughout |
| `regressions.csv` | Geometric mean time change against the control build |
| `regression-cases.csv` | Paired ratios and repeated slowdowns by case |

The five rows cover the two NEON hosts, SSE2, AVX and AVX+FMA.
The runner compares the same backend in both builds using the current benchmark and lockfile.
It alternates launch order and pairs each trial before taking the median.
Compare revisions within a run because runner hardware can change between runs.

The baseline defaults to the first parent. Supply a full lowercase commit SHA in `baseline_sha` to compare
against an earlier revision.
The report infers planner family changes. To identify kernel changes too,
add a commit trailer such as `FFT-Sizes: 18,27,45` or set the manual
`affected_sizes` input. All sizes remain in the report.

The Python utilities here only orchestrate CI and report results.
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
