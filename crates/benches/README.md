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

The separate `Planner audit` workflow compares the current planner with existing
alternatives for every supported size, both precisions, and both directions on
each runner. It divides the work into four size ranges per runner and saves
individual trial medians and CPU/toolchain metadata in the artifacts. Trigger it
manually from Actions; its first version also runs when this branch pushes a
change to the workflow file. This is a substantially larger run than the
regular performance comparison.

The audit uses benchmark-only Cargo features, individually enabled in isolated
builds. `alternative` forces generic mixed radix for powers of two and 81,
swaps between the specialized and generic paths for 3×2^k, selects the radix-3
square for 9, and uses direct butterflies for other odd composites.
`odd81` separately compares direct with the specialized 81 path, and
`generic9` compares generic mixed radix with the direct path at 9. `bluestein`
forces Bluestein for odd primes; `rader` forces it for eligible primes; and
`direct` forces direct butterflies for large eligible primes. Feature builds
do not change the default planner. Results omit alternatives that do not apply
to a size; ratios below 1 favor that alternative over the current planner.
`radix3_first` tests the same mixed-radix algorithm with the radix-3 stage
outermost for the larger 3×2^k family.
Not every mathematically possible algorithm is implemented: in particular,
Good-Thomas is not an available planner choice.

Before timing, each measured algorithm, size, precision, and direction is
checked against RustFFT on a deterministic complex input. These checks catch
incorrect alternatives but do not replace broader accuracy and safety tests.
Use `--verify-only` to run those checks without collecting timings; it uses an
unoptimized build to make the full correctness sweep faster.
Audit binaries include the verification code, which can affect code layout;
confirm promising planner changes with the regular paired performance run.

To audit locally, for example:

```sh
python3 crates/benches/planner_audit.py --source . --sizes 9,15,21,25,27,81,96,192 \
  --trials 3 --rounds 3 --budget-ms 3 --output crates/benches/results/planner-audit.json
```

The figures are screens, not performance guarantees. Confirm close decisions
with longer, alternating trials and compare ratios within each runner. RustFFT
may choose different algorithms and instructions, and its benchmark copies the
input into an in-place buffer.

## N=192 CPU profiling

The `Profile N=192` workflow runs on an x86-64 Linux runner. It builds the
current and `planner-audit-radix3-first` plans with release optimization, native
CPU instructions, line information, and frame pointers. For each build it checks
forward f32 and f64 outputs against RustFFT before running a repeated workload;
it also profiles RustFFT's automatic planner on the same inputs. RustFFT copies
its input to an in-place buffer on each iteration and reuses its plan and scratch,
while Monarch returns a new array. Profiles are separate processes, so compare
hotspots and call paths, not absolute sample counts.

The workflow uses `perf record` with the user-space `cpu-clock` software event
and DWARF call stacks, and saves both self-time and inclusive reports, raw perf
data, binaries, and CPU/toolchain metadata for seven days. The workflow attempts
to set `perf_event_paranoid=2` on its temporary runner to allow user-space
sampling. If unprivileged sampling fails, it retries with `sudo perf` on that
runner; both attempts request user-space samples only. Sampling may still be
unavailable. In that case the job runs the checked workload and saves a status
file and the perf error; no profile is implied by a successful job. The printed iteration rates are diagnostic
only: sampling overhead and runner load differ between processes. Use the paired
performance workflow for timing comparisons.

Choose **Actions → Profile N=192 → Run workflow** and select the branch after
the workflow is available on the default branch. Before then, pushes to
`convert-proc-macro-to-const-generics` that change the workflow or its script
trigger it. The workflow does not change planner selection in the library.

## Full x86 backend audit

The `Full x86 backend audit` workflow compares Monarch with RustFFT's automatic,
SSE, and scalar planners for all sizes 1–200, both precisions, and both
directions. Four independent x86 runner jobs cover 50 sizes each. The workflow
uses three alternating trials of three 5 ms measurement rounds, and saves the
individual trial results, toolchain/CPU metadata, and a CSV grouped by inferred
planner and factorization. The runner and benchmark settings for each shard are
recorded; do not compare absolute times between shards. RustFFT's SSE and scalar
planners may also select different algorithms from its automatic planner, so
their ratios do not isolate SIMD width. Use longer paired measurements to
confirm individual cases before changing dispatch.

The benchmark warms up each RustFFT case for 500 ms, so this full audit takes
substantially longer than the focused performance workflow. Trigger it from
Actions; until it is present on the default branch, a push to the working branch
that changes its workflow or report script also triggers it. The report script
can also analyze existing `planner_audit.py` or `paired_scan.py` results:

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
automatic planner on the same input before sampling. The workflow uses the same
user-space `perf` event and permission fallback as the N=192 workflow, and saves
self-time and inclusive reports, raw samples, binaries, disassembly and runner
metadata. Each size may run on a different CPU; use these profiles to investigate call
paths, and use paired benchmarks for timing comparisons. RustFFT's planners may
select different algorithms, so a comparison does not isolate SIMD width.

Trigger this workflow manually from Actions. Until it is present on the default
branch, changes to its workflow or script on the working branch also trigger it.

## Fused radix-4 experiment

The benchmark-only `planner-audit-fused-radix4` feature fuses consecutive
radix-2 factors in generic mixed-radix plans and uses a shared radix-4 combine
kernel. It does not change the default planner. The `Fused radix-4 experiment`
workflow compares the feature with the default planner on x86 Linux, ARM Linux
and Apple Silicon, with four size shards per runner. Before timing, the audit
checks every measured size, precision and direction against RustFFT. The feature
is measured for sizes whose default plan can actually use it: multiples of four
excluding standalone powers of two and the smaller specialized 3×power-of-two
plans. Other sizes remain in the default and RustFFT measurements as controls.

The workflow runs three paired trials; its raw JSON preserves individual trial
medians. Ratios in its summary are ratios of medians, so use the raw trials for
paired analysis, and remeasure suspected changes with longer benchmarks. Trigger
it manually, or by pushing a change to the workflow on the working branch until
it exists on the default branch. A focused local check can be run with:

```sh
python3 crates/benches/planner_audit.py --source . --sizes 72,96,192 \
  --variant fused_radix4 --trials 3 --rounds 3 --budget-ms 3 \
  --output crates/benches/results/fused-radix4.json
```

## AVX and FMA backend experiment

The `AVX backend experiment` workflow compares three versions of the same FFT
plans for all 200 sizes, precisions and directions on x86: the normal SSE2
backend, 256-bit AVX using separate multiply and add, and 256-bit AVX with FMA.
All three builds use the same source revision and `-C target-cpu=native` flags.
Each case is checked against RustFFT before timing. The CSV and raw JSON retain
paired AVX/SSE2, FMA/AVX and RustFFT comparisons plus CPU/toolchain metadata;
compare ratios within each job. Lane count, scalar tails, rounding and scheduling
can differ, and the compiler may auto-vectorize either build, so these are
end-to-end implementation comparisons, not pure hardware-instruction costs.

The `simd-audit-avx` feature selects 256-bit vectors only when compiling x86-64
with the target AVX feature enabled. `simd-audit-fma` also selects fused
multiply-add when the target FMA feature is enabled. Generic x86 builds keep
SSE2; non-FMA AVX builds use separate multiply and add. These are compile-time
experiments, not runtime CPU dispatch: binaries targeting AVX and FMA must only
run on compatible CPUs. The workflow checks the runner and compiler target for
both features before execution. Production use needs runtime detection and an
SSE2 fallback; these audit features do not supply that dispatch.

The workflow is available by manual dispatch after it reaches the default
branch; before then, pushing a change to its workflow on the working branch
starts it. Measurements use three paired trials with three 3 ms rounds;
confirm meaningful gains and regressions with longer runs before adopting them.

## Shared radix-3 kernel experiment

The benchmark-only `planner-audit-shared-radix3` feature reuses the existing
vector-capable radix-2 stages and mixed-radix radix-3 combine inside the
specialized 3×power-of-two plan. It does not change the default plan. The
`Shared radix-3 kernel experiment` workflow verifies and compares the feature
with the default and RustFFT on x86 Linux, ARM Linux and Apple Silicon. It
measures sizes 6, 12, 24 and 48, plus 96 and 192 as controls, using five paired
trials with three 8 ms rounds. The feature also applies to 96 and 192 when the
separate alternative-planner feature forces the specialized plan.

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

Use the variant by itself. The forced composite and alternative planner
features take precedence when combined with this experiment.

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

`planner-audit-batched` runs the 8-point kernel at lengths 32, 64 and 128,
and the existing 9-point kernel at 36, 72 and 144. Each group combines
four child spectra, followed by a final radix of 1, 2 or 4 respectively
(1 means no extra stage). The 12-point experiment uses the same row
permutation and the same finishing code at lengths 96 and 192.

Run both variants as separate builds to compare base lengths at 72 and 144.
If both Cargo features are enabled in one build, the batched variant takes
precedence at those lengths. The forced composite and alternative planner
features override both experiments.

```sh
cargo test --features planner-audit-batched --test batched
python3 crates/benches/planner_audit.py --source . --single-binary \
  --variant batched --variant base12 --sizes 32,36,64,72,96,128,144,192 \
  --trials 5 --rounds 3 --budget-ms 8 --output crates/benches/results/batched-local.json
```

The optional `--single-binary` flag compiles the same list of up to 20
lengths into one scan executable per Monarch variant. The audit still
verifies and times only the applicable cases for each variant. Use the
same size list and binary layout on both sides of a comparison. Omitting
the flag preserves the normal 20-size shards. The JSON metadata records
which mode was used.

For the forward comparison with both input and output arrays passed by value:

```sh
cargo bench --manifest-path crates/benches/Cargo.toml --bench comparison --features planner-audit-batched -- 'f(32|64)-(32|36|64|72|128|144)$'
```
