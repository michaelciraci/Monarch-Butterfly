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

[RustFFT](https://github.com/ejmahler/RustFFT) and [FFTW](https://www.fftw.org) can choose the FFT length at run time, so comparing them with a library that needs the length at compile time is comparing apples and oranges. With that in mind, knowing the length at compile time can give significant gains.

These charts show the forward `f32` time for every length from 1 to 200, relative to Monarch. At 2x, a library takes twice as long as Monarch. Each dot is one length, and the lines average the 25 nearest lengths.

![FFT times on an Apple M5, relative to Monarch](assets/m5.svg)

![FFT times on an Intel i7-9750H, relative to Monarch](assets/avx2.svg)

On average, Monarch is 3.3x as fast as RustFFT and 2.4x as fast as FFTW on the M5, and 2.8x and 3.4x on x86 (the i7-9750H).

The x86 times use AVX2, which has to be [enabled when you compile](#enabling-avx-and-fma). FFTW is version 3.3.11, built with NEON or AVX2 and planned with `FFTW_PATIENT`. Planning time is not included.

## Long Lengths

FFT lengths are limited by their prime factorization and the compiler’s constant evaluation limits.

Very large FFTs may require additional stack space for temporary buffers. For Rust-spawned threads, this can be increased via [`RUST_MIN_STACK`](https://doc.rust-lang.org/std/thread/index.html#stack-size).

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
