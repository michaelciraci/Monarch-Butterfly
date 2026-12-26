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
//! Every length up to 20,000 is supported, and most longer ones. Any other
//! length is a compile error.

mod butterflies;
mod factors;
mod planner;
mod primes;
mod roots;
mod scalar;
mod simd;
mod staged;
mod statics;
mod two_pass;
mod with_const;

pub use num_complex::Complex;
pub use scalar::FftScalar;

use roots::FftRoots;
use simd::SimdBackend;

// The planner tunes each length up to here. Longer ones use the staged engine.
const MAX_LEN: usize = 200;
const MAX_FACTORS: usize = 8;
const MAX_SIMD_LANES: usize = 16;

/// Writes the forward FFT of `input` into `output`.
///
/// Longer slices run one transform per block of `N` samples.
///
/// # Panics
/// Panics if the slices differ in length, or if `N` does not divide it.
#[inline(always)]
pub fn fft<const N: usize, T: FftScalar>(input: &[Complex<T>], output: &mut [Complex<T>]) {
    planner::transform_all::<N, false, T>(input, output)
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
    planner::transform_all::<N, true, T>(input, output)
}

/// Tests that a length without a plan does not compile. 44,521 is the first.
///
/// ```compile_fail
/// use monarch_butterfly::{fft, Complex};
/// let input = [Complex::new(0.0_f32, 0.0); 44521];
/// let mut output = input;
/// fft::<44521, f32>(&input, &mut output);
/// ```
#[cfg(doctest)]
struct UnsupportedLength;
