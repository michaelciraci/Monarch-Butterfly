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
//! FMA with `RUSTFLAGS="-C target-cpu=x86-64-v3"` or AVX-512F with
//! `RUSTFLAGS="-C target-feature=+avx512f"`. Use `target-cpu=native` for
//! the CPU of this machine. The default is SSE2.
//!
//! For long FFTs, computing the twiddle factors can trigger the compiler's
//! "constant evaluation is taking a long time" diagnostic. If that happens,
//! add `#![allow(long_running_const_eval)]` to your crate.

#[cfg(all(test, batch_sweep))]
mod batch_sweep;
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

// Not a limit: the planner has tuned kernels up to here, and longer lengths use
// the staged engine.
const MAX_TUNED_LEN: usize = 200;

/// Writes the forward FFT of `input` into `output`.
///
/// Each block of `N` samples is a separate transform. Empty slices are valid.
///
/// # Panics
/// Panics if the slices differ in length or the input length is not a multiple of `N`.
#[inline(always)]
pub fn fft<const N: usize, T: FftScalar>(input: &[Complex<T>], output: &mut [Complex<T>]) {
    transform::<N, false, T>(input, output)
}

/// Writes the inverse FFT of `input` into `output`.
///
/// The result is not normalized: `ifft` after [`fft`] scales every sample by `N`.
/// Each block of `N` samples is a separate transform. Empty slices are valid.
///
/// # Panics
/// Panics if the slices differ in length or the input length is not a multiple of `N`.
#[inline(always)]
pub fn ifft<const N: usize, T: FftScalar>(input: &[Complex<T>], output: &mut [Complex<T>]) {
    transform::<N, true, T>(input, output)
}

/// Transforms every block of N samples. A single one skips the slower loop.
#[inline(always)]
fn transform<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    if let (Ok(input), Ok(output)) = (input.try_into(), output.try_into()) {
        let run = const { planner::kernel::<N, INVERSE, T>() };
        run(input, output);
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
