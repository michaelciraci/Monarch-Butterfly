# Comparing FFT batch strategies

Run `TRIALS=9 scripts/batch-sweep.sh` on a NEON or x86-64 SIMD host.
The script writes to `target/batch-sweep/native/` by default. To compare
AVX2 and AVX-512F on one x86 host, run it once with `avx2` and once with
`avx512f` as the first argument. Both use x86-64-v3 as the starting point.
The optional second argument selects the output directory.

To sample several x86 CPUs, dispatch the existing workflow on a branch
containing the experiment.

```sh
gh workflow run avx512.yml --ref add-avx512 -f batch_sweep=true
```

This mode uses a fixed grid independent of the single-FFT workflow inputs.
Each runner measures every supported backend separately. Check the CPU model
in the artifact before combining runners.

## Reading the results

Each trial times a batch call with reused buffers. The benchmark checks
each implementation against RustFFT outside the timer and rotates the
starting plan. Each plan calibrates its iteration count to at least
`SAMPLE_US` microseconds (default 1000) during warmup.

| Plan | What the timer includes |
|---|---|
| current | Public contiguous FFT or inverse FFT on the entire batch |
| hybrid | Multiple transforms and multiple samples per transform in each register, including loads and stores |
| across | Explicit tiled transposes into and out of sample-major order plus the FFT |
| direct | Gathering and scattering individual samples inside the FFT |
| packed | FFT on data already in sample-major order, producing sample-major output |

Group size counts independent transforms processed together. For the three
fully cross-transform plans, a group filling one register uses alternating
real and imaginary components. A group twice that size uses separate real
and imaginary registers. Groups are capped at eight. The hybrid cases
require at least four complex samples per register. Incomplete groups use
the public contiguous kernel. Only complete groups change layout for
`packed`. Treat this case as a diagnostic unless the caller already uses
that layout.

- `timings.csv` records tag, length, precision, direction, batch count, plan,
  group size, zero-based trial and nanoseconds per transform.
- `comparison.csv` includes median times, throughput and paired time ratios.
  A ratio below one favors the candidate over the current batch loop.
- `summary.md` averages ratios geometrically over batches of at least eight
  so that every plan has the same workload mix. Check the full CSV for
  tails, small batches and outliers.

Recheck promising contiguous cases in the public API on several CPUs before
changing dispatch. The experiment uses a fixed factorization for each
length and includes no production planner changes.
