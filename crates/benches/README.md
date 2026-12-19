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

### Const-generic mixed-radix schedule

Run the x86-const-schedule experiment on the current CPU.

```sh
export CARGO_BUILD_JOBS=1
export FFT_SIZES=24,27,36,48,54,81,108,135,162,32,109,191
cargo test --release --features planner-audit-const --lib --test accuracy
python3 -B crates/benches/quick.py --const-schedule --trials 6 --output target/const-schedule.json
```

The experimental schedule covers all 117 standalone mixed-radix lengths.
It uses the closest supported factor pair, smaller radix first, in the
[const-generic kernel](../../src/interleaved/mixed/short_first.rs).
Each row has four interleaved complex samples. Any short input group
comes first, and the second pass reads transposed operands directly.
A const expression selects the kernel for the requested length.
Lengths 32, 109 and 191 are unchanged controls. Rader inner transforms
always use the production schedule.

The harness alternates launch order. Values below one in const/default
mean the experiment was faster. The combined summary includes controls.
Compare the per-length rows on the same CPU before selecting a schedule.

On branch pushes the focused workflow also runs seven x86 shards. Each
runner tests SSE2, AVX and AVX+FMA in separate builds, checks accuracy,
then times both implementations on that runner for six paired trials.
Every shard includes the same three controls and up to 17 target lengths.
The overrides select Monarch's backend. RustFFT plans automatically.
Runner CPUs can vary between shards. Each shard records the CPU, compiler,
target features and raw timings. To reproduce one shard on Linux x86-64
with AVX and FMA, run from the root with stable Rust.

```sh
CARGO_BUILD_JOBS=1 RUSTFLAGS="-C target-cpu=native" python3 -B crates/benches/const_sweep.py target/const-shard-0 --shard 0
```

The const-report artifact contains schedule-cases.csv and schedule.md.
To regenerate it at the measured commit, pass the directory containing
the seven downloaded shard folders to `python3 -B crates/benches/const_sweep.py`.
The report lists median paired time ratios by case and geometric mean
changes by group. Wins use each binary's median ratio against RustFFT.
The pilot group contains the original nine lengths. New covers the other
108. Short rows have height below four. Aligned shapes have both axes
divisible by four. Partial covers the remaining shapes. Width and
divisibility groups overlap these categories. Controls stay separate.
Check the worst regressions, reference drift and new lengths before
applying any group result to production.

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

For primes at least 17 with a supported inner length `m = N - 1`, the
planner chooses interleaved Rader when `m / 2 > 2 * S(m) + 1`. The left
side counts symmetric pairs in the direct odd kernel. The right side
estimates two FFTs plus a pointwise product per bin. Stable Rust cannot
pass an expression involving generic `N` as a const array size, so a
compile-time table maps eligible primes to concrete inner sizes.
The scalar fallback and generic split Rader retain their original rules.
