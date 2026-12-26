#![no_std]

//! Fixed-size FFTs. The planner selects a kernel at compile time.
//!
//! Lengths from 1 to 200 are always supported. Above 200, `f32` and `f64`
//! transforms on AArch64 and x86-64 support every length up to 1,000 and nearly
//! all longer ones. Any other length is a compile error.
//!
//! Three engines do the work: `two_pass` for most lengths up to 200, `staged`
//! for longer ones and large prime factors, and `primes`. `fallback` covers
//! targets without vectors.

#[cfg(all(
    feature = "planner-audit-composite",
    any(target_arch = "aarch64", target_arch = "x86_64")
))]
#[doc(hidden)]
pub use staged::{lanes as staged_lanes, plan, transform as staged_transform};

mod butterflies;
mod factors;
mod fallback;
mod planner;
mod primes;
mod roots;
mod scalar;
mod simd;
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
mod staged;
mod statics;
mod two_pass;
mod with_const;

use num_complex::Complex;
use planner::transform;
#[doc(hidden)]
pub use roots::FftRoots;
#[doc(hidden)]
pub use scalar::FftScalar;
#[doc(hidden)]
pub use simd::{ScalarBackend, SimdBackend};

// The planner tunes each length up to here. Longer ones use the staged engine.
const MAX_LEN: usize = 200;
const MAX_ODD_HALF: usize = MAX_LEN / 2;
const MAX_FACTORS: usize = 8;
const MAX_SIMD_LANES: usize = 16;

/// Writes the forward FFT of `input` into `output`, leaving `input` unchanged.
///
/// Every output sample is overwritten. An unsupported `N` does not compile.
/// The [crate documentation](crate) lists the supported lengths.
///
/// ```compile_fail
/// # use num_complex::Complex;
/// // The first length without a plan.
/// let input = [Complex::new(0.0_f32, 0.0); 2879];
/// let mut output = input;
/// monarch_butterfly::fft::<2879, _>(&input, &mut output);
/// ```
///
/// # Panics
/// Panics if either slice has a length other than `N`.
#[inline(always)]
pub fn fft<const N: usize, T: FftScalar>(input: &[Complex<T>], output: &mut [Complex<T>]) {
    transform::<N, false, T>(input, output)
}

/// Writes the unnormalized inverse FFT of `input` into `output`.
///
/// A forward transform followed by this inverse scales each input sample by
/// `N`. The [crate documentation](crate) lists the supported lengths.
///
/// # Panics
/// Panics if either slice has a length other than `N`.
#[inline(always)]
pub fn ifft<const N: usize, T: FftScalar>(input: &[Complex<T>], output: &mut [Complex<T>]) {
    transform::<N, true, T>(input, output)
}
