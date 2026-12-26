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
| 201 to 20,000 | Every length, for `f32` and `f64` on AArch64 and x86-64 |
| Above 20,000 | Most lengths, for the same types and targets |

Any other length is a compile error. The first one without a plan is 44,521.
Prime factors P above 200 use Rader's algorithm. **It is slow when `P - 1` has
another prime factor above 200**, and every further level doubles the work.
Compared with RustFFT, 467 and 719 took 1.3 to 5 times as long, and 2,879 took 12
to 19 times. This affects 12 lengths up to 1,000 and 12% of those up to 20,000.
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

Primes from about 53 up use Rader's algorithm: two fast transforms of length
`N - 1` and a product with a spectrum computed at compile time. If `(N - 1) / 2`
is prime too, as for 83 or 107, those transforms are slow and the planner
keeps a direct odd butterfly. Shorter primes use that as well, with limits
that depend on the instruction set.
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
[`planner::transform_all`](src/planner.rs). `planner::route` names the kernel for
each length. The largest prime factor decides almost every case, as the table at
the top of that file shows. [Its tests](src/planner/tests.rs) list the exceptions.

- [Two passes](src/two_pass.rs) run most lengths up to 200. The
  [schedule](src/two_pass/schedule.rs) picks the two factors. [Tiles](src/two_pass/tiled.rs)
  keep real and imaginary parts in separate registers, and the other kernels
  work on [rows](src/two_pass/row.rs) of four interleaved samples.
- [The staged engine](src/staged.rs) runs every length above 200 and shorter
  ones with a large prime factor. Its [plan](src/staged/plan.rs) computes the
  factors from the length, and its [passes](src/staged/passes.rs) use one
  [radix](src/staged/radix.rs) each. [Large primes](src/staged/large.rs) are
  convolved in place.
- [Primes](src/primes.rs) have [several bins per register](src/primes/broadcast.rs)
  up to 31, [symmetric butterflies](src/primes/prime.rs),
  [compact direct kernels](src/primes/cyclic.rs) and [Rader](src/primes/rader.rs).
  [Small odd lengths](src/primes/odd.rs) without vectors are there too.
- [The fallback](src/fallback.rs) keeps real and imaginary samples in separate
  arrays. Its Cooley–Tukey kernel handles length 2,
  4 in `f32` on AVX, and composite lengths on targets without vectors.
- [Butterflies](src/butterflies.rs) are the short transforms that these engines
  share. [Complex vectors](src/simd/complex.rs) supply their operators,
  [the vector trait](src/simd.rs) the shuffles, and [the registers](src/simd/vector.rs)
  the arithmetic.
- [Roots](src/roots.rs) holds the root tables. [Statics](src/statics.rs) has the
  table borrows that need a concrete [scalar type](src/scalar.rs). [Factorization](src/factors.rs) also
  finds the generators for Rader. [Measured choices](src/planner/measured.rs)
  lists the planner's exceptions for particular CPUs.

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
Both slices must have the same length, a multiple of `N`. Arrays and vectors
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

Longer buffers run several transforms, one per block of `N` samples. Buffers
of 400 samples hold ten transforms of length 40:

```rust
use monarch_butterfly::fft;
use num_complex::Complex;

let input = [Complex::new(1.0_f32, 0.0); 400];
let mut spectra = [Complex::ZERO; 400];
fft::<40, _>(&input, &mut spectra);
```

The inverse is unnormalized. Applying `ifft` to the result of `fft` scales
the original samples by `N`.

The original FFT kernels were inspired by Elliott Mahler’s [RustFFT](https://github.com/ejmahler/RustFFT).
