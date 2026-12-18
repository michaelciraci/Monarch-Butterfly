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

The **Focused FFT benchmarks** workflow runs five jobs on kernel or
benchmark pushes to the development branch. Two compare automatic
selection on Linux x86 and ARM against RustFFT's automatic planner. Two
compare column schedules on the same architectures. The fifth tests Rader
on x86. Each job publishes its own summary
and raw trials. Run the same checks locally with Python 3.9 or later.

```sh
python3 -B crates/benches/quick.py
python3 -B crates/benches/quick.py --rader
python3 -B crates/benches/quick.py --columns
python3 -B crates/benches/quick.py --columns --sizes 28,88,153 --output target/probe.json
```

The automatic sample covers 18 lengths including small, prime, power-of-two,
four-row and large mixed-radix cases. Use `--sizes` or the manual workflow
input for a particular change. Keep the list stable to reuse compiled binaries.
The harness saves raw measurements in `target/quick.json` unless given
`--output`. The test checks numerical accuracy for every timed transform.
Timing changes are informational. This sample does not estimate a full scorecard.

`--rader` pairs `planner-audit-prime-control` with `planner-audit-rader`
at 109 and 181. The control uses direct odd butterflies except at 181 f64,
which uses Rader with a generic inner FFT. The candidate reuses the
interleaved 108- and 180-point transforms for the cyclic convolutions.
AVX+FMA and Apple Silicon use this candidate by default for both precisions.
In [the x86 comparison](https://github.com/michaelciraci/Monarch-Butterfly/actions/runs/50214077391)
it won 32/32 paired trials and beat RustFFT in all eight cases.
The geometric mean of the eight median time ratios was 0.374.

`--columns` compares a four-column control with `planner-audit-columns` at
11 affected lengths plus control 28. Where one vector holds one complex
f64, the experiment runs one column per call for heights 5 through 12 and
widths 8, 17, 19, 23, 29 and 31. It reuses the same butterflies. The f32
path is an unchanged control. Four trials alternate binary order and report
the median of paired ratios. A narrow/control ratio below 1 favors one
column. Check individual f64 cases before adopting the change.

On x86 the column test forces Monarch's SSE2 backend in both builds, then
runs both binaries against RustFFT automatic and RustFFT SSE separately.
The latter uses `FftPlannerSse` and requires SSE4.1. Both libraries are
compiled for the same host. This compares 128-bit backends and does not
emulate an SSE2-only processor. To use this reference alone, run
`FFT_REFERENCE=sse cargo bench --features simd-audit-sse2` on x86-64.
SSE2 f64 uses one column at 145, 153, 155, 161, 170, 171, 187 and 190.
In [the paired run](https://github.com/michaelciraci/Monarch-Butterfly/actions/runs/50211245419)
it won all 64 trials per reference at those lengths. Lengths 56, 88
and 96 retain four columns.

On ARM the column test compares NEON against automatic RustFFT.
Apple Silicon and Linux AArch64 use one column by default for f64 at
88, 96, 153, 161, 170, 171, 187 and 190. In the same run, Linux ARM won
64/64 paired trials at those lengths and reduced geometric mean time by
7.3%. Four columns won every trial at 56, 145 and 155. Both architectures
use `planner-audit-four` for the control.

## Full CI reports

The manual **Full backend scorecard** workflow runs the same benchmark on Apple
Silicon, Linux ARM and Linux x86. Open the job summary for results or
download the `backend-scorecard` artifact.

Each platform runs five jobs covering 50 lengths each. Every job benchmarks
both revisions on the same runner. To limit compiler memory, paired builds
cover 10 lengths at a time on macOS and up to 20 on Linux. The report
combines all four jobs and requires all 800 cases per backend.

| File | Contents |
| --- | --- |
| `reusable.csv` | Wins, losses and ties over 800 cases per backend |
| `reusable-cases.csv` | Median Monarch/RustFFT ratio for each case |
| `regressions.csv` | Geometric mean time change against the previous revision |
| `regression-cases.csv` | Paired ratios and repeated slowdowns by case |

The five rows cover the two NEON hosts, SSE2, AVX and AVX+FMA.
The runner compares the same backend on both revisions using the current benchmark and lockfile.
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

The power-of-two plans use 2×4, 4×4, 8×4, 8×8 and 8×16 for lengths
8, 16, 32, 64 and 128. The mixed-radix planner tries first-pass heights
in priority order and checks which second-pass widths fit. For example,
55 and 110 both use the same 11-point second pass. The table shows the
selected orientation when more than one factorization fits.

| First pass | Second passes | Lengths in the same order |
| --- | --- | --- |
| 2 | 5, 7, 11, 13, 17, 19, 23, 29, 31 | 10, 14, 22, 26, 34, 38, 46, 58, 62 |
| 3 | 4, 5, 6, 7, 9, 11, 13, 15, 17, 19, 23, 29, 31 | 12, 15, 18, 21, 27, 33, 39, 45, 51, 57, 69, 87, 93 |
| 4 | 17, 19, 23, 29, 31 | 68, 76, 92, 116, 124 |
| 5 | 4, 5, 6, 11, 13, 15, 17, 19, 20, 23, 29, 31 | 20, 25, 30, 55, 65, 75, 85, 95, 100, 115, 145, 155 |
| 6 | 4, 6, 9, 11, 13, 17, 19, 23, 29, 31 | 24, 36, 54, 66, 78, 102, 114, 138, 174, 186 |
| 7 | 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 23, 24, 28 | 28, 35, 42, 49, 56, 63, 70, 77, 84, 91, 98, 105, 112, 119, 126, 133, 140, 147, 161, 168, 196 |
| 9 | 9, 13, 15, 17, 18, 19, 21 | 81, 117, 135, 153, 162, 171, 189 |
| 10 | 4, 5, 6, 8, 9, 11, 12, 13, 15, 16, 17, 19, 20 | 40, 50, 60, 80, 90, 110, 120, 130, 150, 160, 170, 190, 200 |
| 11 | 4, 8, 9, 11, 12, 13, 14, 15, 16, 17, 18 | 44, 88, 99, 121, 132, 143, 154, 165, 176, 187, 198 |
| 12 | 4, 6, 8, 9, 12, 13, 15, 16 | 48, 72, 96, 108, 144, 156, 180, 192 |
| 13 | 4, 8, 13, 14, 15 | 52, 104, 169, 182, 195 |

The first pass determines the number of four-bin groups at compile time.
For example, a 13-point pass fills three groups and one lane of a fourth.
The last group repeats a valid bin in the spare lanes. The second pass
processes lanes independently and the final stores skip the duplicates.
All SIMD backends use the interleaved plans in the table.

Both passes use the same 13-point butterfly at length 169.

The general second pass reads logical columns from four-column tiles.
When the width is not a multiple of four, the last tile ends at the
right edge. For example, width 11 reads columns 0–3, 4–7 and 7–10,
using column seven only once. Width nine and the wide output permutations
at 16 and 24 use dedicated schedules.

Six second passes share a Good-Thomas permutation. Widths 14, 21 and 28
combine the 7-point butterfly with a 2-, 3- or 4-point butterfly.
Widths 15, 18 and 20 use 3×5, 2×9 and 4×5, respectively.
The permutation handles the ordering between the two factors without
additional twiddle multiplications.

The two-row first pass adds and subtracts pairs
of samples. With two scalar lanes per vector, the planner uses Good-Thomas.
Wider vectors use contiguous columns and twiddles. At lengths 10, 14, 22 and 26,
these choices were faster for f64 and f32 respectively on Apple NEON.

When the first pass has three rows and the width is coprime to three,
the planner normally uses Good-Thomas at 12, 15, 21, 33, 39, 51, 57, 69, 87 and 93.
The AVX and AVX+FMA backends use contiguous columns and twiddles
when the compiler target enables AVX-512F. On the Xeon 6975P-C,
LLVM generated costly masked loads for the strided permutation.
The SSE2 and NEON backends keep Good-Thomas.
Permuting the input and output avoids twiddle multiplication between
passes. The fourth lane after transposition holds a duplicate that the
final stores skip.

For a second pass of width nine, the first pass handles column zero
without twiddle multiplication. Columns 1–4 and 5–8 fill two complete
tiles. The same 9-point butterfly built from two radix-3 stages finishes
each group of up to four first-pass bins. The 81-point plan uses that
butterfly on both passes. The standalone 9-point plan is unchanged.

The 7-, 11-, 13-, 17-, 19-, 23-, 29- and 31-point butterflies share a symmetric DFT. Each
opposite pair of samples contributes one sum and one difference.
The two corresponding output bins share the cosine sum and use
opposite signs for the sine term. At 168 points the second pass uses
a 3×8 Good-Thomas decomposition.

The 10-point pass uses a 2×5 Good-Thomas decomposition. Each 5-point
transform shares the cosine and sine sums between opposite bins. The
last transpose contains two padding lanes that are dropped at output.
The standalone 10-point FFT uses the two-row plan with a 5-point second pass.
