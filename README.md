[![Build](https://github.com/michaelciraci/Monarch-Butterfly/actions/workflows/rust.yml/badge.svg)](https://github.com/michaelciraci/Monarch-Butterfly/actions/workflows/rust.yml)
[![](https://img.shields.io/crates/v/monarch-butterfly)](https://crates.io/crates/monarch-butterfly)
[![](https://docs.rs/monarch-butterfly/badge.svg)](https://docs.rs/monarch-butterfly/)

# Monarch Butterfly

This prototype computes forward and inverse FFTs of fixed lengths. The size is a const generic, and twiddle factors are computed at
compile time on stable Rust. The planner selects a fixed-size kernel or
composes smaller butterflies.

| Length | Supported |
|---|---|
| 1 to 200 | Every length |
| 201 to 1,000 | Every length, for `f32` and `f64` on AArch64 and x86-64 |
| Above 1,000 | Nearly every length, for the same types and targets |

Any other length is a compile error. Up to 20,000 only 23 lengths are
missing, starting with 2,879. Primes above 200 use Rader's algorithm. It is slow
when `N - 1` has another prime factor above 200, as for 467 or 719.
Lengths above 200 take longer to compile, about
12 seconds for forward and inverse transforms of length 1,000 in both precisions.

On SIMD targets, the planner searches for [compatible factor pairs](crates/benches/README.md#public-interleaved-plans)
in a shared set of butterflies. It estimates the work for both passes,
including partially filled SIMD tiles, register pressure and transpose
costs. On x86, measured factor preferences can override the cost estimate.
Once the factors are fixed, the planner chooses a tile width and decides
whether to pad short transposed rows. The same transform handles every
shape selected for that width.
For example, the same eight-point first pass works with 17-, 19- and
23-point second passes. The scalar backend keeps its existing plans.

For a prime length `N`, the planner can use Rader's algorithm when an
interleaved FFT of length `N - 1` is available. It compares the estimated
cost of two such transforms and a spectral product with a direct odd
butterfly. The convolution kernel is precomputed at compile time.
The direct butterfly orders the samples by powers of a primitive root, so
its coefficients fit in two short tables instead of a square matrix.

On AArch64 and x86-64, the planner chooses between interleaved and
tiled SIMD kernels at compile time. The tiled kernels keep real and imaginary
components in separate vectors and transpose between passes.

The library supports `no_std` and uses stack storage without heap allocation.
It is an example implementation, not a performance-optimized release.

## Enabling more CPU features

Monarch chooses its SIMD code when you compile and does not check the CPU at
run time. By default, Rust builds x86-64 programs for any x86-64 CPU, which
limits Monarch to SSE2. On an Intel i7-9750H, enabling AVX and FMA made
lengths 1 to 200 about twice as fast on average.

```sh
# The CPU of the machine doing the build
RUSTFLAGS="-C target-cpu=native" cargo build --release

# Any x86-64 CPU with AVX2 and FMA
RUSTFLAGS="-C target-cpu=x86-64-v3" cargo build --release
```

The cost is portability. The binary can crash with an illegal instruction on
a CPU that lacks the enabled features, so keep the default if you don't know
where it will run. To make the choice permanent, set `rustflags` in your
project's `.cargo/config.toml`. A library cannot set this for the programs
that depend on it.

No Cargo feature is needed. AArch64 builds use NEON by default. This
repository's own config sets `target-cpu=native`, which does not carry over
to projects that depend on Monarch.

## Finding the code

Start with [`fft` and `ifft`](src/lib.rs), then follow
[`planner::transform`](src/planner.rs). It checks for direct rows,
interleaved kernels, compact direct primes and interleaved Rader before calling
`FftPlan::apply_complex`. The latter handles specialized x86 composites,
small odd transforms and the split-complex fallback.

- [Interleaved transforms](src/interleaved.rs) work directly on complex
  samples. [Mixed radix](src/interleaved/mixed.rs) selects factors and
  shares row butterflies with the [native tiles](src/interleaved/native/tiled.rs).
- [Split-complex storage](src/kernels.rs) keeps real and imaginary samples
  in separate arrays. Its submodules implement [Cooley–Tukey](src/kernels/cooley_tukey.rs),
  [prime butterflies](src/kernels/prime.rs), [compact direct primes](src/kernels/cyclic.rs),
  and [Rader](src/kernels/rader.rs), which also has an interleaved entry point.
- [The staged engine](src/interleaved/native/tiled/staged.rs) runs every
  length above 200 and shorter ones with a large prime factor, with one pass
  per [radix](src/interleaved/native/tiled/radix.rs). [Large primes](src/interleaved/native/tiled/large.rs)
  are convolved in place.
  It computes the factors, strides and twiddles from the length.
- [Factorization](src/factors.rs) supplies the planner and the kernels with
  the same ascending prime factors. [The vector trait](src/simd.rs) holds
  the shuffles that every instruction set shares. [The registers](src/simd/vector.rs)
  supply their arithmetic. [Complex vectors](src/simd/complex.rs) add the
  operators that all butterflies are written with.

## Tests and benchmarks

Run these commands from the repository root with stable Rust. No Python setup is needed.

```sh
cargo test                       # API, safety, planner and numerical tests
cargo bench                      # Compare 8, 21, 33, 64 and 192 with RustFFT
FFT_SIZES=21,33 cargo test --test accuracy
FFT_SIZES=21,33 cargo bench
```

Each selected length runs forward and inverse transforms in both `f32` and
`f64`. The benchmark prints nanoseconds per transform and Monarch time
divided by RustFFT time. **A ratio below 1 favors Monarch.**

`FFT_SIZES` takes up to 20 comma-separated supported lengths. Cargo
recompiles the selected lengths when that list changes. The default tests
cover representative lengths. Run `./scripts/all-sizes.sh test` to check
lengths 1 to 200 in small groups as CI does, or `./scripts/all-sizes.sh bench`
to benchmark them. See the [benchmark notes](crates/benches/README.md) for the
focused benchmarks, full sweeps and comparisons with an earlier commit.

## Usage

`fft` and `ifft` borrow the input and overwrite a separate output buffer.
Both slices must contain exactly `N` complex samples. Arrays and vectors
can be passed by reference. Use the same buffers across repeated calls.

```rust
use monarch_butterfly::{fft, ifft};
use num_complex::Complex;

let input: Vec<_> = (0..8).map(|i| Complex::new(i as f32, 0.0)).collect();
let mut spectrum = [Complex::ZERO; 8];
let mut scaled_input = [Complex::ZERO; 8];

fft::<8, _>(&input, &mut spectrum);
ifft::<8, _>(&spectrum, &mut scaled_input);
```

The inverse is unnormalized. Applying `ifft` to the result of `fft` scales
the original samples by `N`.

The original FFT kernels were inspired by Elliott Mahler’s [RustFFT](https://github.com/ejmahler/RustFFT).
