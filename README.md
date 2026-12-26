# Monarch Butterfly

[![Build](https://github.com/michaelciraci/Monarch-Butterfly/actions/workflows/rust.yml/badge.svg)](https://github.com/michaelciraci/Monarch-Butterfly/actions/workflows/rust.yml)
[![](https://img.shields.io/crates/v/monarch-butterfly)](https://crates.io/crates/monarch-butterfly)
[![](https://docs.rs/monarch-butterfly/badge.svg)](https://docs.rs/monarch-butterfly/)

FFT library that uses Rust const generics. Since the length is known at compile time, we can pre-compute the twiddles inline the function calls through the stack because we know what function we're going to call for the different precision/lengths.

## Usage

```rust
use monarch_butterfly::{fft, ifft, Complex};

let input = [Complex::new(1.0_f32, 0.0); 8];
let mut output = [Complex::ZERO; 8];

fft::<8, f32>(&input, &mut output);
```

Batched FFTs are supported (for an FFT length of 40, passing in a input and output slice of length 160 will do 4 FFTs).

## Enabling AVX and FMA

SIMD code is chosen when you compile, not at run time. Compiling with the CPU's features will improve performance.

```sh
RUSTFLAGS="-C target-cpu=x86-64-v3" cargo build --release  # any CPU with AVX2 and FMA
RUSTFLAGS="-C target-cpu=native" cargo build --release     # this machine's CPU
```

The original kernels were inspired by Elliott Mahler's
[RustFFT](https://github.com/ejmahler/RustFFT).
