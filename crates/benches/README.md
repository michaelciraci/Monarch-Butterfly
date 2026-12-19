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

## Focused checks

The **Focused FFT benchmarks** workflow runs
on Linux x86 and ARM for kernel or benchmark pushes to the development
branch. The jobs compare automatic selection against RustFFT, column
schedules, prime plans, portable kernels, square layouts, split blocks,
split butterfly arithmetic, native SIMD tiles, Rader inner transforms and
factor costs. Linux x86 also checks forced SSE2 factor costs.
Each publishes its summary, raw trials,
CPU details (`cpu.txt`) and Rust target features (`target-cfg.txt`).
Check the CPU model before comparing jobs or runs.
Run the same checks locally with Python 3.9 or later.

```sh
python3 -B crates/benches/quick.py
python3 -B crates/benches/quick.py --rader
python3 -B crates/benches/quick.py --portable --output target/portable-rows.json
python3 -B crates/benches/quick.py --columns
python3 -B crates/benches/quick.py --columns --sizes 28,88,153 --output target/probe.json
```

The automatic sample covers 18 lengths including small, prime, power-of-two,
four-row and large mixed-radix cases. Use `--sizes` or the manual workflow
input for a particular change. Keep the list stable to reuse compiled binaries.
The harness saves raw measurements in `target/quick.json` unless given
`--output`. The test checks numerical accuracy for every timed transform.
Timing changes are informational. This sample does not estimate a full scorecard.

`--rader` samples 18 primes on both sides of the cost threshold.
The control (`planner-audit-prime-control`) disables interleaved Rader,
leaving the direct odd butterfly or generic split Rader plan in place.
The candidate (`planner-audit-rader`) forces interleaved Rader whenever
the inner length is supported. Use the automatic sample or the full
scorecard to measure the planner's actual choices.

`--columns` compares `planner-audit-four` against `planner-audit-columns`.
The latter forces one column when a vector holds one complex sample and
the first pass has more than four rows. Both use the same factor pair.
Short first passes and f32 are controls. For example, 28 uses 4×7 and
77 uses 7×11. Four trials alternate binary order. The final column is
the median of paired candidate/control times. Values below 1 favor the
candidate.

On x86 the column test forces Monarch's SSE2 backend in both builds, then
runs both binaries against RustFFT automatic and RustFFT SSE separately.
The latter uses `FftPlannerSse` and requires SSE4.1. Both libraries are
compiled for the same host. This compares 128-bit backends and does not
emulate an SSE2-only processor. To use this reference alone, run
`FFT_REFERENCE=sse cargo bench --features simd-audit-sse2` on x86-64.
On ARM the column test compares NEON against automatic RustFFT.

### SIMD factor selection

Run `python3 -B crates/benches/quick.py --cost native` to compare the
standard scheduler (`planner-audit-standard`) with the default cost planner.
The focused workflow records
`quick-arm-cost` and `quick-x86-cost`. On x86-64, `--cost sse2` forces SSE2
in both builds and runs the automatic and SSE RustFFT references separately
(`quick-x86-sse2-cost`). Each sample includes unchanged controls.
The final column is the median of paired candidate/control times.

The default planner keeps the regular four-column plan as a fallback. It
searches the same factor pairs for a split layout accepted by the native
scheduler. Each pair uses the widest supported vector that fits both
dimensions, including the existing 128-bit fallback on AVX. The smaller
butterfly runs first. Length 54 can change from 3×18
to 6×9, while 27 has no alternative pair in the catalog.

The score charges both passes for whole vectors, estimates excess live
inputs against 32 NEON or 16 x86 vector registers, and includes transpose
and repeated store costs. The register budget approximates pressure even
on targets with extra registers. For overlapping x86 tiles, the score also
charges for repeated twiddle products and estimates how many first-pass
outputs spill while transposing a tile. A new pair must fill at least half the
tile area with distinct samples. For two lanes and at most three column
groups, it must fill the tiles completely. Forced interleaved and full-width
tile audits retain the regular factorization.

### Portable row experiment

Run `python3 -B crates/benches/quick.py --portable --sizes 16,25,49,64,81,100,121,144,169`
to isolate square interleaved plans on AArch64 or x86-64. Omit `--sizes`
for the 18 lengths used in the focused CI jobs. Each block of four trials puts each
build in every launch position once and immediately after every other
build once. Each candidate/control column reports the median of paired
time ratios. Below 1 is faster.

| Variant | Cargo feature | Implementation |
| --- | --- | --- |
| Control | Default | Target SIMD |
| Unrolled | `simd-audit-portable` | Safe Rust with explicit row unrolling |
| from_fn | `simd-audit-portable-from-fn` | Safe Rust with `core::array::from_fn` |
| Loop | `simd-audit-portable-loop` | Independent columns for square plans, unrolled portable rows elsewhere |

All builds keep the same planner and input layout. The from_fn build also
disables the shared mixed-radix unrolling helper. Explicit unrolling only
applies to release builds with debug assertions off. The split fallback
keeps its usual backend throughout.

Compare each square plan separately. The planner can choose a rectangle
even for a perfect square, such as 4×9 for length 36 and 7×28 for 196.
The loop reuses the same butterfly in both passes and leaves vector
width to LLVM. It uses ordinary complex
multiplication during the transpose, which can round differently from
the fused products in the other variants. The portable rows request
`Float::mul_add`, which can call software math in standalone `no_std`
builds. The benchmark enables `num-traits/std` through its dependencies.

### Square layout experiment

The focused workflow publishes `quick-x86-square-layouts` and
`quick-arm-square-layouts`. Leave the workflow's optional sizes blank
for the nine square plans.

Run `python3 -B crates/benches/quick.py --square-layouts --output target/square-layouts.json`
to compare the nine square plans using the same balanced four trials.
The control is the original portable column loop. The `roots` build stores
twiddle components in contiguous compile-time rows. The `tiled` build
multiplies rows first, then transposes 4×4 blocks and handles leftover
edges separately. The `both` build enables both changes. Use `--portable`
for a separate comparison with intrinsics.

### Split block experiment

Run `python3 -B crates/benches/quick.py --split-blocks --output target/split-blocks.json`
or inspect the focused workflow artifacts `quick-x86-split-blocks` and
`quick-arm-split-blocks`. Each job tests the same nine squares in four
balanced trials. All candidate/control ratios use the original column loop.

| Variant | Cargo feature | Schedule |
| --- | --- | --- |
| Control | `simd-audit-portable-loop` | Original column loop |
| roots | `simd-audit-twiddle-rows` | Contiguous twiddle rows |
| split | `simd-audit-split` | Contiguous twiddles and split intermediate rows, full column loop |
| split4 | `simd-audit-split-4` | Same split rows, groups of four columns plus a tail |

The split kernels multiply by twiddles and transpose while storing the
first pass. The second pass reads real and imaginary values from separate
arrays. Compare split with roots to assess the layout and scheduling
changes, then split4 with split to isolate blocking. The group size
leaves LLVM free to choose the actual SIMD width.

### Split butterfly arithmetic

Run `python3 -B crates/benches/quick.py --split-arithmetic --output target/split-arithmetic.json`
or inspect `quick-x86-split-arithmetic` and `quick-arm-split-arithmetic`.
Each job runs four builds on the same CPU for the nine square plans.
The control uses the default intrinsics. The three candidates are the
original column loop, Split4 and `simd-audit-split-arithmetic`.

The last build carries separate real and imaginary arrays through
the shared butterfly formulas in both passes. It keeps Split4's
twiddle rows, transposed intermediate storage and four-column groups.
The last column reports the median of the paired arithmetic/Split4
time ratios. Below 1 favors split butterfly arithmetic. Use the
control columns to measure the gap to the intrinsic implementation.

### Native split SIMD

Run `python3 -B crates/benches/quick.py --native-split --output target/native-split.json`
or inspect `quick-x86-native-split` and `quick-arm-native-split`. Each job
compares four builds in balanced order over 20 lengths. The sample includes
short two-lane butterflies, narrow AVX prime butterflies and controls.
Lengths 139 and 191 exercise Rader alongside their inner transforms at
138 and 190, respectively.

| Build | Transform |
| --- | --- |
| default | `simd-audit-interleaved` keeps the original kernels as the control on every host |
| overlap | `simd-audit-native-split` constructs square vectors from individual lanes and uses an unfused twiddle product |
| tiles | `simd-audit-tiles` forces full-width SIMD tiles where both dimensions fit at least one vector |
| scheduled | `simd-audit-scheduled` selects the tile width or interleaved kernels at compile time |

The tiled builds use the existing factor pair for mixed plans and also
cover radix-2 squares. NEON and SSE2 use four f32 or two f64 columns.
AVX uses eight f32 or four f64 columns. If either dimension is shorter,
the scheduled AVX build tries 128-bit vectors for both passes. Each pass
shifts the final vector back to fit its row. The twiddle product uses
the backend multiply-add, fused on NEON and AVX with FMA.

AArch64 and x86-64 use the scheduler by default.
For narrow four-lane AVX tiles, a prime second pass can use up to 24
inputs, or 16 if the last tile repeats at least half its lanes.
Full-width tiles and composite second passes skip this limit.

The scheduler keeps interleaved squares for sides up to four and for
power-of-two sides on x86 or two-lane backends. Two-lane tiles normally allow
up to eight inputs per butterfly (16 registers for real and imaginary
components). Below four rows, splitting requires more than one row
vector of work and three first-pass column groups. NEON requires all
three groups to be full. Narrow AVX allows a partial last group, and
SSE2 stays interleaved for these short shapes. On NEON, when the first
pass has four to eight inputs, the second can have up to sixteen.
The transposed rows then contain at least two full vectors, and the
second pass needs no twiddle product or transpose.

Compare scheduled/control and tiles/control within a job. The overlap
build also enables portable rows, so its rectangular cases measure a
different change. The final columns show paired median tiles/overlap and
scheduled/tiles time ratios. Values below 1 favor the numerator.
No audit feature is enabled by default.

### Rader inner transforms

Run `python3 -B crates/benches/quick.py --rader-inner` or inspect
`quick-x86-rader-inner` and `quick-arm-rader-inner`. Compare primes with their standalone inner FFTs
on the same CPU. The control uses interleaved kernels and `scheduled`
uses the default planner. The two outlined builds enable
`planner-audit-outline` to keep the inner forward and inverse FFTs in
separate functions. This leaves standalone transforms unchanged.
Compare `outlined/scheduled` to measure the effect on the default plan
and `outlined/interleaved_outlined` to compare layouts with the same
call boundaries. Group results by CPU model before drawing conclusions.

## Full CI reports

On normal pushes to `convert-proc-macro-to-const-generics`, **Optimization
sweeps** runs a full comparison against the first parent for each first-parent
commit changing `src/` or `Cargo.toml`. Automatic runs prefix artifacts with
the commit SHA. On branch creation or a history rewrite, only the tip is
checked for library changes.

The **Full backend scorecard** workflow also runs manually on Apple
Silicon, Linux ARM and Linux x86. Open the job summary for results or
download the `backend-scorecard` artifact.

To benchmark the default factor planner across all 4,000 cases,
check only `cost` in **Run workflow** or run this from the pushed branch.

```sh
gh workflow run backend-audit.yml --ref "$(git branch --show-current)" -f cost=true
```

Both builds use the selected commit and identical backend settings.
Only the control enables `planner-audit-standard`. The reusable scorecard
compares that candidate with RustFFT. In the regression files,
`current_ns` measures the candidate and `previous_ns` measures the standard
scheduler. Ratios below 1 favor the candidate. This mode ignores
`baseline_sha`. The workflow rejects selecting both `cost` and `scheduled`.

To compare the generic SIMD scheduler with interleaved kernels, check
`scheduled` in **Run workflow** or run this from the pushed branch.

```sh
gh workflow run backend-audit.yml --ref "$(git branch --show-current)" -f scheduled=true
```

This mode ignores `baseline_sha` and builds both planners from the selected
commit. The candidate enables `simd-audit-scheduled` and the control enables
`simd-audit-interleaved` even on AArch64. The reusable
scorecard compares scheduled Monarch with RustFFT. In the regression files,
`current_ns` is scheduled and `previous_ns` is interleaved. Ratios below 1 favor
the scheduler. Use `affected_sizes` to label a subset of interest.

Leave both checkboxes unchecked for the usual comparison between revisions.
Each platform runs four jobs covering 50 lengths each. Every job benchmarks
both builds on the same runner. To limit compiler memory, paired builds
cover 10 lengths at a time on macOS and up to 20 on Linux. The report
combines all four jobs and requires all 800 cases per backend.

| File | Contents |
| --- | --- |
| `reusable.csv` | Wins, losses and ties over 800 cases per backend |
| `reusable-cases.csv` | Median Monarch/RustFFT ratio for each case |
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

To run the **Good-Thomas layout comparison** manually on the current branch,
use `gh workflow run avx-backend-audit.yml --ref "$(git branch --show-current)"`.
The workflow pairs `planner-audit-coprime`
with `planner-audit-twiddled` on the same revision. Ratios below 1 favor
Good-Thomas. Lengths 18, 27 and 45 serve as controls. The x86 job compares
native and x86-64-v3 builds on the same host. If native enables AVX-512,
the job also runs `native-no-avx512` with native tuning and AVX-512F
disabled. It checks that AVX2 and FMA remain enabled and no AVX-512
features remain. Each artifact includes `results.json`, CPU details,
effective target features and the timed binaries. The 22 lengths are measured
in batches of 20 and 2 on Linux or 10, 10 and 2 on macOS. Each batch has its own directory under `bin/`.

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
prime factors of `k`, counted with multiplicity. The planner minimizes

```
ceil(w / 4) * h * S(h) + ceil(h / 4) * w * S(w)
```

This estimates row operations for each pass, charging partial tiles as
full tiles. Ties favor fewer first-pass rows. The estimate ignores the
cost of permutations, register spills and cache effects. It is a heuristic
to evaluate with the paired scorecard.

### Column schedule and layouts

With two scalar lanes per vector, four simultaneous complex columns
consume four registers per row. The planner uses a single column for
heights above four when the height exceeds eight or the width exceeds
sixteen. Both schedules use the same butterflies. The single-column
schedule gives LLVM independent lanes with only lane zero observable.
The tiled schedule transposes groups of four before the second pass.

For coprime dimensions, a two-row pass can use Good-Thomas when a vector
holds one complex number. Three-row passes use it unless the wider x86
backend targets AVX-512F, where strided permutation produced masked loads.
The layout comparison above tests this separately. Widths 14, 15, 18,
20, 21, 24 and 28 use shared Good-Thomas butterflies internally.

### Prime selection

For primes at least 17 with a supported inner length `m = N - 1`, the
planner chooses interleaved Rader when `m / 2 > 2 * S(m) + 1`. The left
side counts symmetric pairs in the direct odd kernel. The right side
estimates two FFTs plus a pointwise product per bin. Stable Rust cannot
pass an expression involving generic `N` as a const array size, so a
compile-time table maps eligible primes to concrete inner sizes.
The scalar fallback and generic split Rader retain their original rules.
