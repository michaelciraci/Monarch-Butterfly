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

The **Focused FFT benchmarks** workflow runs on Linux x86 and ARM.
It measures the production planner against RustFFT and runs a separate
Rader experiment. An x86 job also compares SSE2 column schedules inside Rader.
Each job records raw trials, CPU details and target features. Use Python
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
Compare CPU models before interpreting differences across runs.

On x86-64, use `simd-audit-sse2`, `simd-audit-avx` or `simd-audit-fma`
to benchmark a specific Monarch backend on a compatible host. RustFFT
selects its own backend automatically. For a separate SSE4.1 reference
use `FFT_REFERENCE=sse cargo bench --features simd-audit-sse2`.

### Paired planner experiments

On a matching branch push, **Focused FFT benchmarks** runs five opt-in
comparisons. Production sweeps leave all five off. For `small` and `radix25`, the
before build uses `planner-audit-legacy-<study>` to restore the old plan
and the candidate uses production. For the other studies, the before build
uses production and the candidate enables `planner-audit-<study>`.

| Study | Candidate | Targets |
| --- | --- | --- |
| `radix25` | Use a shared 5 × 5 butterfly with inter-stage twiddles only when no existing factor pair works | 125 and 175 |
| `small` | Invoke the existing row butterfly directly with identical lanes, keeping lane zero | 6 and x86-64 f32 at 5 |
| `fused` | Feed fixed groups of first-pass bins to the second butterfly using one complex value per group for f64 and two for f32 | 14 standalone SSE2 mixed lengths with largest prime factor 3 |
| `product` | Multiply the spectrum on load in the inverse Rader FFT using the grouped kernel with four complex values per group | 16 interleaved Rader primes above 100 |
| `padded` | Run Bluestein with an internal mixed-radix FFT of length 180, 216 or 360 | 83, 107, 167 and 179 |

The fused study keeps the planner's factor pair. The compiler can still
spill intermediate values. The product study changes both the inverse
schedule and where multiplication happens, so its timing measures both
effects together. The forward inner FFT stays on the production schedule.
The padded study chooses the first supported length in the list that fits
a linear convolution of length `2*N - 1`. The public limit remains 200.

Each study runs on two x86 runners, which can have the same CPU model.
The fused study forces SSE2 for both builds and leaves Rader alone. The
others run on SSE2, AVX and AVX+FMA on each x86 host and on one native
Linux ARM runner. Run the portable checks on Apple Silicon with `native`.
Use a machine that supports the selected instructions. The previous
`smooth`, `prime` and `eleven` studies remain available locally.

```sh
export CARGO_BUILD_JOBS=1
export RUSTFLAGS="-C target-cpu=native"
python3 -B crates/benches/family_audit.py fused sse2 target/fused
python3 -B crates/benches/family_audit.py product native target/product
python3 -B crates/benches/family_audit.py padded native target/padded
```

The harness checks candidate accuracy against RustFFT, builds both binaries,
then alternates launch order over six paired trials. It checks both precisions
and directions. Each `family-<study>-<host>-<replica>` artifact records the
CPU and Rust target features. Backend directories contain `samples.json`,
`cases.csv` and `report.md`. To regenerate the CSV and summary from a
downloaded artifact at the measured revision, run e.g.

```sh
python3 -B crates/benches/family_audit.py product avx family-product-x86-1/avx --replay
```

Time changes are geometric means of per-case median candidate/default
ratios. Wins compare each build with its own RustFFT auto timings. Check
reference drift, losses and consistent slowdowns separately from controls.
The radix-25 report separates other multiples of 25 and potential Rader
callers from the two targets. Packed Rader at 149 and 173 f64 is a control
in the direct-prime study. Compare repeated runs separately and keep
experimental wins out of the production scorecard.

### Const-generic mixed-radix schedule

Standalone AVX and AVX+FMA mixed transforms use the
[short-first kernel](../../src/interleaved/mixed/short_first.rs) when a
supported factor pair exists with at least four columns. The planner
chooses the closest pair and runs the smaller butterfly first. Rader
inner transforms retain their previous planner. SSE2 and ARM are unchanged.

The [117-length experiment](https://github.com/michaelciraci/Monarch-Butterfly/actions/runs/50536227559)
compared this schedule with the previous planner. To reproduce the paired
analysis, use the scripts and instructions at commit `b85b2c6`.

### Large prime factors on x86-64

For a prime `p > 31`, all three x86-64 backends use
[Good-Thomas](../../src/lib.rs) at `N = 2p`. A radix-2 butterfly pairs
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

### SSE2 Rader column experiment

Compare the standalone 112 FFT and its Rader caller at 113 on x86-64.

```sh
python3 -B crates/benches/quick.py --sse2-columns --sizes 112,113 --trials 8
```

All four binaries force Monarch SSE2. RustFFT selects its backend automatically.
Standalone FFTs use the production schedule in every build. The experimental
`planner-audit-columns` feature enables `simd-audit-sse2` and extends the
standalone f64 column schedule to Rader's inner FFTs. The experiment also
unrolls the second-pass stores inside Rader to avoid copying full rows and
gathering lane zero at width 28.

| Variant | Rader column schedule | Rader inner FFTs |
| --- | --- | --- |
| default | Current | Inline |
| single | Single, unrolled stores | Inline |
| outlined | Current | Separate calls |
| both | Single, unrolled stores | Separate calls |

The focused workflow runs eight trials on one runner. Each variant occupies
each launch position twice. With no size override it covers seven Rader
primes and their seven standalone inner lengths in one build per variant.
Use the standalone lengths to check timing variation across builds.
Each ratio is the median of per-trial ratios. Values below one favor the
numerator. Check `both/single` for the effect of outlining with single columns,
`both/outlined` for the effect of changing columns with outlining, and
`both/default` for the overall change. Use `single/default` on f32 as a control.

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
Good-Thomas permutations retain priority. Rader keeps the original pressure
rule because its inner FFTs can behave differently in the convolution.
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
