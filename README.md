[![Build](https://github.com/michaelciraci/Monarch-Butterfly/actions/workflows/rust.yml/badge.svg)](https://github.com/michaelciraci/Monarch-Butterfly/actions/workflows/rust.yml)
[![](https://img.shields.io/crates/v/monarch-butterfly)](https://crates.io/crates/monarch-butterfly)
[![](https://docs.rs/monarch-butterfly/badge.svg)](https://docs.rs/monarch-butterfly/)

# Monarch Butterfly

This prototype computes forward and inverse FFTs for 1 through 200 complex
samples. The size is a const generic, and twiddle factors are computed at
compile time on stable Rust. The planner selects a fixed-size kernel or
composes smaller butterflies. For example, seven SIMD plans share a
9-point second pass, from 3×9 (27 samples) to 12×9 (108 samples).
They also share the code that loads columns, applies twiddle factors
and transposes intermediate results.

On SIMD targets, the planner automatically keeps real and imaginary parts
together through both passes for [compatible factor pairs](crates/benches/README.md#public-interleaved-plans).
It chooses the two butterflies and their order at compile time. For example,
55 and 65 use the same 5-point first pass with 11- and 13-point second passes.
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
