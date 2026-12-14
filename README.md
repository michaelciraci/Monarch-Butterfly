[![Build](https://github.com/michaelciraci/Monarch-Butterfly/actions/workflows/rust.yml/badge.svg)](https://github.com/michaelciraci/Monarch-Butterfly/actions/workflows/rust.yml)
[![](https://img.shields.io/crates/v/monarch-butterfly)](https://crates.io/crates/monarch-butterfly)
[![](https://docs.rs/monarch-butterfly/badge.svg)](https://docs.rs/monarch-butterfly/)

# Monarch Butterfly

This prototype computes forward and inverse FFTs for 1 through 200 complex
samples. The size is a const generic, and twiddle factors are computed at
compile time on stable Rust. A size dispatcher selects fixed-size kernels or
composes smaller transforms. The composition takes its factors as separate
const parameters, so intermediate arrays have exact lengths without unstable
generic const expressions. The 5-point kernel shares work between paired bins;
the 7-point leaf pairs conjugate terms in a direct DFT.

On SIMD targets, the planner automatically keeps real and imaginary parts
together through both passes at [26 supported lengths](crates/benches/README.md#public-interleaved-plans).
The scalar backend keeps its existing plans.

The library supports `no_std` and uses stack storage without heap allocation.
It is an example implementation, not a performance-optimized release.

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
