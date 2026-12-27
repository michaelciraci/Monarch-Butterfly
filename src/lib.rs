#![no_std]

//! FFTs whose length is a const generic, planned at compile time.
//!
//! ```
//! use monarch_butterfly::{fft, Complex};
//!
//! let input = [Complex::new(1.0_f32, 0.0); 8];
//! let mut output = [Complex::ZERO; 8];
//! fft::<8, f32>(&input, &mut output);
//! ```
//!
//! SIMD code is chosen when you compile, not at run time. On x86-64, enable AVX2 and
//! FMA with `RUSTFLAGS="-C target-cpu=x86-64-v3"`, or use `target-cpu=native` for the
//! CPU of this machine. The default is SSE2.

// Reading the implementation
//
// fft and ifft share the slice and batch handling below. planner::kernel
// chooses a function at compile time for one block of N samples.
// For example, fft::<40, f32> on AVX takes the two_pass path. It treats
// the input as ten rows of four samples, transforms the four columns
// together, applies twiddle factors, transposes, then runs length-four FFTs.
//
// staged plans a sequence of passes for longer transforms. primes handles
// prime lengths, sometimes calling the planner again for a smaller FFT.
// All three share the short FFTs in butterflies and the vector types in simd.
mod butterflies;
mod factors;
mod planner;
mod primes;
mod roots;
mod scalar;
mod simd;
mod staged;
mod statics;
mod tuning;
mod two_pass;
mod with_const;

pub use num_complex::Complex;
pub use scalar::FftScalar;

use roots::FftRoots;
use simd::Vector;

// The planner tunes each length up to here. Longer ones use the staged engine.
const MAX_LEN: usize = 200;
const MAX_SIMD_LANES: usize = 16;

/// Writes the forward FFT of `input` into `output`.
///
/// Longer slices run one transform per block of `N` samples.
///
/// # Panics
/// Panics if the slices differ in length, or if `N` does not divide it.
#[inline(always)]
pub fn fft<const N: usize, T: FftScalar>(input: &[Complex<T>], output: &mut [Complex<T>]) {
    transform_all::<N, false, T>(input, output)
}

/// Writes the inverse FFT of `input` into `output`.
///
/// The result is not normalized: `ifft` after [`fft`] scales every sample by `N`.
/// Longer slices run one transform per block of `N` samples.
///
/// # Panics
/// Panics if the slices differ in length, or if `N` does not divide it.
#[inline(always)]
pub fn ifft<const N: usize, T: FftScalar>(input: &[Complex<T>], output: &mut [Complex<T>]) {
    transform_all::<N, true, T>(input, output)
}

#[inline(always)]
fn transform<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    let run = const { planner::kernel::<N, INVERSE, T>() };
    let input: &[_; N] = input.try_into().expect("input length must match FFT size");
    let output: &mut [_; N] = output
        .try_into()
        .expect("output length must match FFT size");
    run(input, output)
}

/// Transforms every block of N samples. A single one skips the slower loop.
#[inline(always)]
fn transform_all<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    if input.len() == N && output.len() == N {
        transform::<N, INVERSE, T>(input, output);
    } else {
        blocks::<N, INVERSE, T>(input, output);
    }
}

/// Keep the loop out of the single-transform path. Batching one transform
/// per SIMD lane was slower for most lengths.
#[inline(never)]
fn blocks<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    assert!(
        input.len() == output.len(),
        "input and output must have the same length"
    );
    let (input, rest) = input.as_chunks::<N>();
    assert!(
        rest.is_empty(),
        "input length must be a multiple of the FFT size"
    );
    let run = const { planner::kernel::<N, INVERSE, T>() };
    for (input, output) in input.iter().zip(output.as_chunks_mut::<N>().0) {
        run(input, output);
    }
}
