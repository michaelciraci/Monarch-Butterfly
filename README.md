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

Batched FFTs are supported (for an FFT length of 40, passing in an input and output slice of length 160 will do 4 FFTs).

The crate is `no_std`.

## Long Lengths

For very long lengths, such as primes above 32768, the compiler stops with "constant evaluation is taking a long time". Add `#![allow(long_running_const_eval)]` to your crate to build them anyway.

## Enabling AVX and FMA

SIMD code is chosen when you compile, not at run time. Compiling with the CPU's features will improve performance.

```sh
RUSTFLAGS="-C target-cpu=x86-64-v3" cargo build --release  # any CPU with AVX2 and FMA
RUSTFLAGS="-C target-cpu=native" cargo build --release     # this machine's CPU
```

The original kernels were inspired by Elliott Mahler's
[RustFFT](https://github.com/ejmahler/RustFFT).
