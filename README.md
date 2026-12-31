# Monarch Butterfly

[![Build](https://github.com/michaelciraci/Monarch-Butterfly/actions/workflows/rust.yml/badge.svg)](https://github.com/michaelciraci/Monarch-Butterfly/actions/workflows/rust.yml)
[![](https://img.shields.io/crates/v/monarch-butterfly)](https://crates.io/crates/monarch-butterfly)
[![](https://docs.rs/monarch-butterfly/badge.svg)](https://docs.rs/monarch-butterfly/)

An FFT library built on Rust const generics. Because the length is known at compile time, the twiddle factors are precomputed and each call goes straight to the code for that length and precision.

## Usage

```rust
use monarch_butterfly::{fft, Complex};

let input = [Complex::new(1.0_f32, 0.0); 8];
let mut output = [Complex::ZERO; 8];

fft::<8, f32>(&input, &mut output);
```

`ifft` is the inverse. It is not normalized, so `ifft` after `fft` scales every sample by the length.

You can run several FFTs in one call. For example, passing two slices of length 160 to `fft::<40, _>` computes four 40-point FFTs.

The crate is `no_std`.

## Performance

[RustFFT](https://github.com/ejmahler/RustFFT) can choose the FFT length at run time, so comparing it with a library that needs the length at compile time is comparing apples and oranges. With that in mind, knowing the length at compile time can give significant gains.

These charts show the time per FFT for every length from 1 to 200, on a log scale. Lower is better.

![FFT times on an Apple M5: Monarch is 3.3x as fast as RustFFT on average](assets/m5.png)

![FFT times on an Intel i7-9750H: Monarch is 2.8x as fast as RustFFT on average](assets/avx2.png)

The Intel times use AVX2, which has to be [enabled when you compile](#enabling-avx-and-fma).

## Long Lengths

FFT lengths are limited by their prime factorization and the compiler’s constant evaluation limits.

If the compiler reports "constant evaluation is taking a long time", add `#![allow(long_running_const_eval)]` to your crate.

## Enabling AVX and FMA

SIMD code is chosen when you compile, not at run time. Compiling with the CPU's features will improve performance.

```sh
RUSTFLAGS="-C target-cpu=x86-64-v3" cargo build --release  # any CPU with AVX2 and FMA
RUSTFLAGS="-C target-cpu=x86-64-v4" cargo build --release  # any CPU with AVX-512
RUSTFLAGS="-C target-cpu=native" cargo build --release     # this machine's CPU
```

The original kernels were inspired by Elliott Mahler's
[RustFFT](https://github.com/ejmahler/RustFFT).
