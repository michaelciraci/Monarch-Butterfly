# Fast performance scan

See the [backend scorecard](#backend-scorecard) for full 800-case comparisons.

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

## Paired CI comparison

The `Performance comparison` GitHub Actions workflow builds two checkouts on
standard x86-64 Linux, ARM64 Linux, and Apple Silicon macOS runners. It runs
focused correctness tests on the candidate, then compares the baseline and
candidate against RustFFT on the same runner. It also tests and benchmarks the
candidate with the `force-direct-primes` Cargo feature enabled, selecting the
direct planner through size 200. This compares direct with the default planner,
which uses the same prime-selection rule across backends: Rader for large
eligible f64 primes and direct butterflies for the other odd primes. The
Bluestein implementation remains available for future planner work, but is
not selected by default within the currently supported sizes. The `experimental-rader` feature instead
selects Rader for every eligible prime in both precisions; this measurement mode is substantially
slower for several sizes. If both features are enabled together,
`force-direct-primes` takes precedence. Each outer trial alternates measurement
order; the JSON artifact retains each trial's median. The workflow also puts a
table of medians and ratios in its job summary and keeps artifacts for seven
days. It does not fail the job for a performance change: hosted runners can be
noisy, so repeat suspected differences before drawing conclusions.

Until this workflow exists on the default branch, pushes to
`convert-proc-macro-to-const-generics` that change the workflow, benchmark,
transform, or focused-test files trigger it. After it exists on the default
branch, select **Actions → Performance comparison → Run workflow**, choose the
candidate branch, and optionally enter a baseline full commit SHA, branch, or
tag. The checked-out branch's commit is always the candidate. Pushes and manual
runs without a baseline use the candidate itself as the baseline. In that case
the baseline/candidate ratio shows measurement noise, while direct/candidate
measures the planner choice. The default sizes are
`17,19,23,29,31,37,41,43,61,62,67,70,71,73,89,93,97,101,103,107,109,113,124,127,151,157,163,167,173,179,181,191,193,197,199`.
Manual runs can supply other sizes or ranges, such as `31,53-61,199`.

The comparison uses the candidate's benchmark harness and pinned benchmark
`Cargo.lock` for both Monarch revisions, building different revisions in
separate directories with `-C target-cpu=native`. When both checkouts are the
same clean revision, the default-planner binary is reused. Both revisions must
expose the current `fft` and `ifft` API and compile on the selected runner.
RustFFT uses its own runtime planner and may use instruction sets beyond
Monarch's SSE2 backend on x86. The RustFFT timing includes copying the
input into an in-place buffer and reuses its plan and scratch space; Monarch
receives its input by value. Read the ratios as results for these measurement
conditions, not as a universal speed ranking. CPU metadata, compiler version,
flags, revision IDs and benchmark settings accompany the trial medians. A
`candidate/baseline` ratio below 1 means the candidate was faster; likewise,
`candidate/rustfft` below 1 means Monarch was faster than RustFFT on that runner.
`direct/candidate` compares the feature-enabled direct planner with the
default candidate; a value below 1 favors direct. `rader_feature/candidate`
compares the Rader-feature build with the default.
`rader_feature/direct` compares the two feature builds. For sizes outside a
probe's selection, that feature build uses the same algorithm as the candidate;
for example, size 103 does not select Rader. Compare ratios within each runner,
not absolute times across runners.

`--probe-rustfft-backends` additionally measures RustFFT's scalar planner and,
where available, its SSE planner. By default it probes only sizes 163, 181,
193, 197, and 199 that are also in `--sizes`; override that set with
`--backend-probe-sizes`. The `scalar/auto` and `sse/auto` ratios compare those
planners against RustFFT's automatic planner on the same runner. Planners may
choose different algorithms, and compiler auto-vectorization can affect the
scalar implementation, so these ratios do not isolate instruction width. The
JSON metadata lists the available probes and measured sizes.

To run the same comparison locally, check out both revisions in separate
folders and run from the candidate checkout:

```sh
python3 crates/benches/paired_scan.py \
  --baseline /path/to/baseline --candidate . \
  --sizes 31,62,103,163,193,199 --trials 4 --rounds 3 --budget-ms 5 --probe-direct --probe-rader --probe-rustfft-backends \
  --output crates/benches/results/paired.json
```

The baseline and candidate must be clean checkouts for their recorded Git
revisions to describe the code accurately. The benchmark reads their files; it
does not change either checkout. GitHub Actions checks out clean revisions.
The default branch filter can be updated or removed if this working branch is
renamed.

## Full planner audit

The `Planner audit` workflow compares Monarch with RustFFT for all 200
lengths, both precisions and both directions on each runner. It splits the
work into four size ranges per runner and saves individual trial medians
and CPU and toolchain metadata. Run it manually from Actions or push a
change to the workflow file on the working branch.

The default audit also compares two prime strategies in separate builds.
`rader` forces Rader for supported primes. `direct` forces direct
butterflies for large primes eligible for Rader. Pass `--variant` once
per desired experiment to replace that list. The default planner and
RustFFT remain the controls. Ratios below 1 in a variant/candidate column
favor the variant.

Before timing, each measured algorithm, size, precision, and direction is
checked against RustFFT on a deterministic complex input. These checks catch
incorrect alternatives but do not replace broader accuracy and safety tests.
Use `--verify-only` to run those checks without collecting timings; it uses an
unoptimized build to make the full correctness sweep faster.
Audit binaries include the verification code, which can affect code layout;
confirm promising planner changes with the regular paired performance run.

Run a focused prime comparison locally with the following command.

```sh
python3 crates/benches/planner_audit.py --source . --sizes 17,31,103,163,193,199 \
  --trials 3 --rounds 3 --budget-ms 3 --output crates/benches/results/planner-audit.json
```

The figures are screens, not performance guarantees. Confirm close decisions
with longer, alternating trials and compare ratios within each runner. RustFFT
may choose different algorithms and instructions, and its benchmark copies the
input into an in-place buffer.

## Backend scorecard

Open the latest successful [Full backend scorecard](https://github.com/michaelciraci/Monarch-Butterfly/actions/workflows/backend-audit.yml)
run for the seven-row table. Each full run publishes its table in the job summary
and saves `scorecard.md` and `scorecard.csv` in the `backend-scorecard` artifact.
The CSV includes the commit for tracking changes. Focused runs cover selected
lengths only and leave the full results unchanged.

Each backend has 800 comparisons against RustFFT's automatic planner, covering
lengths 1–200, f32 and f64, forward and inverse. Each case uses the median of
three within-trial Monarch/RustFFT time ratios. Ratios below one count as
Monarch wins and exact ties count separately. These timings include passing
Monarch an array by value and copying RustFFT's input before its in-place FFT.
Use the [matched buffers comparison](#comparing-identical-input-and-output-buffers)
for immutable input.

### Historical baseline

These are the last complete sweeps before the combined workflow. The source
links identify the different revisions and runs. All seven rows had zero ties.

| Backend | Monarch wins | RustFFT wins | Monarch win rate | Source |
|---|---:|---:|---:|---|
| NEON — Apple Silicon | 442 | 358 | 55.25% | [f9b31dd][arm-baseline] |
| NEON — Linux ARM | 386 | 414 | 48.25% | [f9b31dd][arm-baseline] |
| SSE2 | 183 | 617 | 22.88% | [fd825f9][x86-baseline] |
| AVX | 270 | 530 | 33.75% | [0d74e3f][avx-baseline] |
| AVX+FMA | 342 | 458 | 42.75% | [fd825f9][x86-baseline] |
| SSE2 + interleaved | 192 | 608 | 24.00% | [fd825f9][x86-baseline] |
| AVX+FMA + interleaved | 379 | 421 | 47.38% | [fd825f9][x86-baseline] |

[arm-baseline]: https://github.com/michaelciraci/Monarch-Butterfly/actions/runs/48984128097
[avx-baseline]: https://github.com/michaelciraci/Monarch-Butterfly/actions/runs/48980880452
[x86-baseline]: https://github.com/michaelciraci/Monarch-Butterfly/actions/runs/49053093679

### Full audit

Each host runs four 50-length jobs. The two ARM rows use default dispatch.
The ARM artifacts also contain interleaved measurements. The x86 jobs test
five Monarch builds and RustFFT's automatic, SSE and scalar planners.

In `families.csv`, compare `interleaved_over_fma` to measure the planner
and inlining change on AVX+FMA. Compare `interleaved_over_base` to
measure the backend change with the same planner. The columns
`interleaved_base_over_auto` and `interleaved_over_auto` compare the two
interleaved builds with automatic RustFFT. A ratio below one favors the numerator.

The workflow uses three alternating trials of three 5 ms measurement rounds, and saves the
individual trial results, toolchain/CPU metadata, and a CSV grouped by inferred
planner and factorization. The runner and benchmark settings for each shard are
recorded; do not compare absolute times between shards. RustFFT's SSE and scalar
planners may also select different algorithms from its automatic planner, so
their ratios do not isolate SIMD width. Use longer paired measurements to
confirm individual cases before changing dispatch.

The benchmark warms up each RustFFT case for 500 ms, so this full audit takes
substantially longer than the focused performance workflow. The full audit
runs on manual dispatch and when a push to `convert-proc-macro-to-const-generics`
changes `backend-audit.yml`, `analyze_families.py` or `scorecard.py`.

To regenerate the table, download the 12 measurement artifacts from one
full run into a directory with one subdirectory per artifact. The command
requires the full commit SHA and rejects incomplete or mixed results.

```sh
python3 crates/benches/scorecard.py "$ARTIFACTS" --revision "$SHA" --csv scorecard.csv
```

For individual `planner_audit.py` or `paired_scan.py` results, run

```sh
python3 crates/benches/analyze_families.py results.json --csv families.csv
```

Planner labels mirror the current default selection rules, including the f64
Rader override; they are inferred rather than exported from the library and must
be updated if those rules change. Reported ratios are medians of within-trial
ratios. These measurements use the input and scratch conventions described in
the paired comparison section above.

When interpreting factorization groups, distinguish shared code from nested FFT
plans. Generic `CooleyTukey` recursively calls its own radix-2, radix-3 and
other combine kernels; it does not invoke the standalone `Radix2Butterfly` for
power-of-two subproblems. `Radix3PowerOfTwo` and Rader each have their own
inner routines. Improving a shared combine kernel can affect many lengths, but
improving a standalone transform does not automatically improve every larger
transform that has that size as a factor.

## Cross-family x86 profiles

The `Profile FFT families` workflow profiles sizes 48, 72, 81, 128, 192 and
193 on x86 Linux, with one runner per size. For each size it records forward
`f32` and `f64` call stacks for Monarch, RustFFT's automatic planner, and
RustFFT's SSE planner. Each selected implementation is checked against the
automatic planner on the same input before sampling. The workflow samples user-space
CPU time with `perf` and retries with `sudo perf` if needed. Check the status
files to confirm sampling succeeded. Artifacts include self-time and inclusive
reports, raw samples, binaries, disassembly and runner metadata. Each size
may run on a different CPU. Use these profiles to investigate call paths
and paired benchmarks for timing comparisons. RustFFT's planners may select
different algorithms, so a comparison does not isolate SIMD width.

Trigger this workflow manually from Actions. Until it is present on the default
branch, changes to its workflow or script on the working branch also trigger it.

## AVX and FMA backend experiment

The `AVX backend experiment` workflow measures 8, 16, 17, 24, 32, 36, 40, 44,
48, 60, 64, 72, 80, 88, 96, 120, 128, 132, 144, 160, 176 and 192 points on
one x86 runner. It compares the previous and current AVX+FMA builds,
the default SSE2 backend and RustFFT in both precisions and directions.
At 8, 32, 36, 64, 72, 128 and 144 it also tests the batched plan with
SSE2 and AVX+FMA. The `batch+FMA/FMA` column measures
the plan change on AVX+FMA. The `batch+FMA/batch` column compares
backends with the same plan.

### Public interleaved plans

The focused job runs four builds with the same direct controls.

| Build | Public plans | Inlining of `fft` and `ifft` |
| --- | --- | --- |
| `batched_avx_fma` | Batched where available | Compiler choice |
| `square_public` | 4×4 at 16 and 8×8 at 64, otherwise as above | Compiler choice |
| `square_inline` | Same as `square_public` | Forced at all sizes |
| `interleaved` | 21 interleaved lengths, otherwise as in `batched_avx_fma` | Forced for interleaved kernels, compiler choice for the fallback |

The `interleaved_base` build uses the same plans as `interleaved` with
the default SIMD backend (SSE2 on x86). Only the four builds in the
table include the direct controls. Both interleaved builds enable
`planner-audit-interleaved`, which includes `planner-audit-square`.

| First pass × second pass | Lengths in the same order |
| --- | --- |
| 2×4, 4×4, 8×4, 8×8, 8×16 | 8, 16, 32, 64, 128 |
| 6×4, 6×6 | 24, 36 |
| 10×4, 10×6, 10×8, 10×12, 10×16 | 40, 60, 80, 120, 160 |
| 11×4, 11×8, 11×12, 11×16 | 44, 88, 132, 176 |
| 12×4, 12×6, 12×8, 12×12, 12×16 | 48, 72, 96, 144, 192 |

The 10-point pass uses a 2×5 Good-Thomas decomposition. Each 5-point
transform shares the cosine and sine sums between opposite bins. The
last transpose contains two padding lanes that are dropped at output.
The standalone 10-point FFT keeps its existing plan.

The 11-point pass computes four columns together. It pairs inputs at
indices `j` and `11 - j` to share work between opposite frequency bins.
The final transpose has three valid rows and a duplicate row. The second
pass keeps each lane independent and drops the duplicate at output.
The standalone 11-point FFT keeps its existing plan.

The public wrappers inline the selected kernels. For other lengths they
borrow the input for a separate function with no inline hint.
Adding `planner-audit-inline` forces that function inline too. All these
experiments are opt-in.

Use the public FFT table in `stability.txt` for ratios of aligned borrowed
calls paired by launch. Compare `new/inline` at 16 and 64 to check that
selective inlining retains the square kernel gains. Check `new/public` at
17 for effects on the unchanged fallback plan. At the 19 other lengths
the new build also changes the algorithm. Compare `new/base` for the
AVX+FMA and SSE2 versions of the same plans. Use `monarch_over_rustfft` in
`matched.csv` to compare public calls to RustFFT within one process.
`binary-sizes.csv` reports file and text section sizes in bytes for the
focused executables, including RustFFT and the direct controls.

The baseline is the parent of the most recent first-parent commit touching
`src/` or `Cargo.toml`. This keeps a separate workflow commit from changing
the baseline. Both revisions must support `simd-audit-fma`.

All builds use the current benchmark harness and `-C target-cpu=native`.
Each Monarch build is checked against RustFFT before timing. The historical
comparison in `results.json` and `families.csv` passes Monarch an array by
value and copies input to RustFFT's in-place buffer. Seven trials rotate
the execution order with three 8 ms rounds per case. A value of 0.90 in
`fma_over_previous_fma` means the new build took 10% less time. The JSON
includes both revisions, the CPU, compiler and individual trial results.
For by-value calls, `square_inline_over_public` in `families.csv` measures
the inlining change and `square_inline_over_auto` compares to RustFFT
with a timed input copy. The `interleaved_over_public`,
`interleaved_over_inline` and `interleaved_over_auto` columns compare
the new public path with the two square builds and RustFFT respectively.
Keep these separate from the matched timings.

The `simd-audit-avx` feature selects 256-bit vectors only when compiling x86-64
with the target AVX feature enabled. `simd-audit-fma` also selects fused
multiply-add when the target FMA feature is enabled. Generic x86 builds keep
SSE2; non-FMA AVX builds use separate multiply and add. These are compile-time
experiments, not runtime CPU dispatch: binaries targeting AVX and FMA must only
run on compatible CPUs. The workflow checks the runner and compiler target for
both features before execution. Production use needs runtime detection and an
SSE2 fallback; these audit features do not supply that dispatch.

Pushing changes to the workflow, `planner_audit.py`, `src/` or `Cargo.toml` on
`convert-proc-macro-to-const-generics` starts the focused run. Once manual
dispatch is available, select `full_sweep` to measure 1–200 in four jobs
and include AVX without FMA. The sweep runs three trials of three 3 ms
rounds. Compare ratios within each job.

### Comparing identical input and output buffers

Use `matched.csv` for the focused comparison against RustFFT. Each pair
uses the same immutable input and separate output arrays in one process.
Both calls use the same optimizer barriers. Monarch returns an array that
is assigned to the output. RustFFT uses `process_immutable_with_scratch`.
Planning, scratch allocation, initialization and correctness checks happen
outside the timing loop. Each output is checked against RustFFT in place.
The original by-value results remain available separately.

The report pairs five-round medians within each launch and takes the
median of those ratios across launches. The job summary shows 64-byte
aligned buffers on the pinned CPU when available. The CSV also covers
ordinary scheduling and the offset tests at 8 and 64. A ratio below 1
favors the numerator.

| Column | Comparison |
| --- | --- |
| `monarch_over_rustfft` | Public Monarch call divided by RustFFT |
| `wide_over_monarch` | Inlined 64-point batched kernel divided by the public call using the same backend |
| `narrow_over_wide` | First batch using 128-bit vectors divided by the same kernel using 256-bit vectors on AVX+FMA |
| `square_over_monarch` | Direct interleaved kernel divided by the public call at 16 or 64 |
| `square_over_rustfft` | Direct interleaved kernel divided by RustFFT immutable |
| `square_over_wide`, `square_over_narrow` | Direct 8×8 kernel divided by each inlined 64-point control |
| `square_wins_vs_rustfft` | Launches where the interleaved kernel beat RustFFT, out of `pairs` |
| `rectangle_over_monarch`, `rectangle_over_rustfft` | Direct rectangular kernel divided by the public call and RustFFT at 32 or 128 |
| `rectangle_wins_vs_rustfft` | Launches where the rectangular kernel beat RustFFT, out of `pairs` |

All four builds above call `audit_square` at 16 and 64 and
`audit_rectangle` at 32 and 128. These direct calls are forced inline.
Both kernels keep complex pairs interleaved across two butterfly passes
with twiddle multiplication and a transpose in between. The `interleaved`
build also uses the rectangular kernels through the public API.

At 64 the wide and narrow controls always use the earlier batched
algorithm with the same radix-4 and radix-2 finishing stages. Compare
the direct square kernel against both to isolate the algorithm change.
On ARM both widths use the same backend, so their ratio checks timing
variation. Compare `square_over_monarch` in the two square builds to see
how closely public calls track direct entry.

### Diagnosing variation at 8 and 64

The focused AVX workflow adds `--stability` to the single-binary audit
for both the matched comparison and the layout diagnostics.
It runs the same binaries again after saving the ordinary results. Each
of seven launches per implementation runs once with the normal CPU set
and once pinned to the first allowed Linux CPU. The order alternates.
Each layout gets five timed rounds after calibration. CPU IDs are sampled
at round boundaries, so a thread that migrates and returns may go undetected.
On macOS the diagnostic skips pinning and reports CPU IDs as -1.

`stability.csv` records individual rounds. `stability.txt` reports
max/min ratios for four comparisons, where 1 means equal times.

| Column | What varies |
| --- | --- |
| Within | Rounds in one process with fixed caller padding |
| Across | Process medians with fixed caller padding |
| Frame | Four amounts of caller stack padding in one process, using the ordinary by-value timing loop |
| Buffer | Borrowed input or output shifted by 0, 16, 32 or 48 bytes from a 64-byte boundary, one at a time |

The stack marker is a local address modulo 4096. Grouping by its low
six bits can reveal sensitivity to caller layout. Compiler temporaries
can have different offsets. The borrowed test checks the actual offsets
of both buffers.
The last table compares batched AVX+FMA and batched default across
the four stack layouts and again with both borrowed buffers aligned.
Compare backends within each calling convention.

`stack-sweep.csv` records a separate 64-point f32 forward test for
both batched backends. Within one process per backend, it visits 64
caller padding sizes in 64-byte steps, then repeats in reverse order.
Use `stack_mod4096` to check actual coverage and whether a slow region
repeats on the return pass.

To reproduce on an AVX+FMA host, run

```sh
python3 crates/benches/planner_audit.py --source . --single-binary --stability \
  --variant avx_fma --variant batched --variant batched_avx_fma \
  --variant square_public --variant square_inline --variant interleaved_base --variant interleaved \
  --sizes 8,16,17,24,32,36,40,44,48,60,64,72,80,88,96,120,128,132,144,160,176,192 --trials 7 --rounds 3 --budget-ms 8 \
  --output crates/benches/results/stability/results.json
```

## Shared radix-3 kernel experiment

The benchmark-only `planner-audit-shared-radix3` feature reuses the existing
vector-capable radix-2 stages and mixed-radix radix-3 combine inside the
specialized 3×power-of-two plan. It does not change the default plan. The
`Shared radix-3 kernel experiment` workflow verifies and compares the feature
with the default and RustFFT on x86 Linux, ARM Linux and Apple Silicon. It
measures sizes 6, 12, 24 and 48, plus 96 and 192 as controls, using five paired
trials with three 8 ms rounds.

Trigger the workflow manually after it reaches the default branch. Before then,
pushing a change to its workflow on the working branch starts it. Ratios in the
summary are ratios of medians; the JSON artifact retains individual trials for
paired analysis.

## Batched 12-point experiment

The opt-in `planner-audit-base12` feature tests a 3×4 Good-Thomas butterfly
on its own and as the first pass of larger transforms. Each SIMD lane
computes one strided 12-point transform. The pass writes the results in
the order consumed by the next stage. Leftover columns use the same
butterfly with a one-lane backend.

| Length | Stages in execution order |
| --- | --- |
| 12 | 12 |
| 72 | 12 × 3 × 2 |
| 84 | 12 × 7 |
| 96 | 12 × 4 × 2 |
| 144 | 12 × 3 × 4 |
| 192 | 12 × 4 × 4 |

Run the variant by itself to measure the 12-point plan at every listed length.

```sh
cargo test --features planner-audit-base12 --test base12
python3 crates/benches/planner_audit.py --source . --variant base12 \
  --sizes 12,72,84,96,144,192 --trials 5 --rounds 3 --budget-ms 8 \
  --output crates/benches/results/base12-local.json
```

The audit verifies both directions and precisions before timing and reuses
RustFFT's work buffer. For a separate forward comparison with fixed-size
arrays consumed by value on both sides, run the Criterion benchmark with
and without the feature. Both harnesses reuse RustFFT plans and scratch.
Compare ratios within each harness.

```sh
cargo bench --manifest-path crates/benches/Cargo.toml --bench comparison -- 'f(32|64)-(12|72|84|96|144|192)$'
cargo bench --manifest-path crates/benches/Cargo.toml --bench comparison --features planner-audit-base12 -- 'f(32|64)-(12|72|84|96|144|192)$'
```

## Comparing batched butterflies

`planner-audit-batched` computes length 8 as separate four-point transforms
for the even and odd output bins. Length 32 starts with eight four-point
transforms so all eight AVX f32 lanes can work together. Lengths 64 and
128 start with eight-point transforms, and 36, 72 and 144 use nine-point
transforms. Each batch combines four child spectra, followed by a final
radix-2 or radix-4 stage if needed. The 12-point experiment uses the same row
permutation and the same finishing code at lengths 96 and 192.

Run both variants as separate builds to compare base lengths at 72 and 144.
If both Cargo features are enabled in one build, the batched variant takes
precedence at those lengths.

```sh
cargo test --features planner-audit-batched --test batched
python3 crates/benches/planner_audit.py --source . --single-binary \
  --variant batched --variant base12 --sizes 8,32,36,64,72,96,128,144,192 \
  --trials 5 --rounds 3 --budget-ms 8 --output crates/benches/results/batched-local.json
```

For focused comparisons, pass `--single-binary` with an explicit `--sizes`
list or range. Each Monarch variant compiles the full selection into one
executable, even when the list exceeds 20 lengths. The audit verifies and
times only the applicable cases for each variant. For broad sweeps, omit
`--single-binary` to keep the normal 20-size shards and limit compiler
memory use. The JSON metadata records which mode was used.

For the forward comparison with both input and output arrays passed by value:

```sh
cargo bench --manifest-path crates/benches/Cargo.toml --bench comparison --features planner-audit-batched -- 'f(32|64)-(8|32|36|64|72|128|144)$'
```
