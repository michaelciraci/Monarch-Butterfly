#![cfg_attr(not(feature = "std"), no_std)]

//! Fixed-size FFTs. The planner selects a kernel at compile time.
//!
//! Lengths from 1 to 200 are always supported. Above 200, `f32` and `f64`
//! transforms on AArch64 and x86-64 support every length whose prime factors
//! are at most 199 and not 83, 107, 149, 167, 173 or 179. Any other length is
//! a compile error.
//!
//! Interleaved kernels operate directly on complex samples. Split kernels
//! work with separate real and imaginary arrays.

#[cfg(all(
    feature = "planner-audit-composite",
    any(target_arch = "aarch64", target_arch = "x86_64")
))]
#[doc(hidden)]
pub use interleaved::native::tiled::{
    power::PowerControl,
    staged::{plan, Staged},
};

mod factors;
mod interleaved;
mod kernels;
mod planner;
mod simd;

use kernels::Rader;
use num_complex::Complex;
use num_traits::{Float, FloatConst};
use planner::{transform, RADER_PLANS};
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
/// // 211 is a prime above 199.
/// let input = [Complex::new(0.0_f32, 0.0); 211];
/// let mut output = input;
/// monarch_butterfly::fft::<211, _>(&input, &mut output);
/// ```
///
/// # Panics
/// Panics if either slice has a length other than `N`.
#[inline(always)]
pub fn fft<const N: usize, T: FftRoots<N>>(input: &[Complex<T>], output: &mut [Complex<T>]) {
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
pub fn ifft<const N: usize, T: FftRoots<N>>(input: &[Complex<T>], output: &mut [Complex<T>]) {
    transform::<N, true, T>(input, output)
}

/// Scalar operations required by the fixed-size FFT kernels.
#[doc(hidden)]
pub trait FftScalar: Float + FloatConst {
    const HALF: Self;
    const SQRT3_OVER_2: Self;
    /// Whether measured large-prime Rader dispatch is suitable for this scalar.
    #[doc(hidden)]
    const PREFER_LARGE_RADER: bool = false;
    #[doc(hidden)]
    const PREFER_DIRECT_FIVE: bool = false;
    #[doc(hidden)]
    const PREFER_DIRECT_ODD_F64: bool = false;
    type Simd: SimdBackend<Self>;

    /// Converts a compile-time f64 coefficient to this scalar type.
    fn from_f64(v: f64) -> Self;

    /// Adds while permitting algebraic reassociation by the compiler.
    fn algebraic_add(self, rhs: Self) -> Self {
        self + rhs
    }

    /// Subtracts while permitting algebraic reassociation by the compiler.
    fn algebraic_sub(self, rhs: Self) -> Self {
        self - rhs
    }

    /// Multiplies while permitting algebraic reassociation by the compiler.
    fn algebraic_mul(self, rhs: Self) -> Self {
        self * rhs
    }

    /// Uses a fused multiply-add for f32 and relaxed multiply-add for f64.
    fn kernel_mul_add(self, rhs: Self, addend: Self) -> Self {
        self.mul_add(rhs, addend)
    }
}

impl FftScalar for f32 {
    const HALF: Self = 0.5;
    const SQRT3_OVER_2: Self = (trig_const::sqrt(3.0) / 2.0) as f32;
    const PREFER_DIRECT_FIVE: bool = true;
    type Simd = simd::F32;

    #[inline(always)]
    fn from_f64(v: f64) -> Self {
        v as f32
    }
}

impl FftScalar for f64 {
    const HALF: Self = 0.5;
    const SQRT3_OVER_2: Self = trig_const::sqrt(3.0) / 2.0;
    const PREFER_LARGE_RADER: bool = true;
    const PREFER_DIRECT_ODD_F64: bool = true;
    type Simd = simd::F64;

    #[inline(always)]
    fn from_f64(v: f64) -> Self {
        v
    }

    #[inline(always)]
    fn algebraic_add(self, rhs: Self) -> Self {
        f64::algebraic_add(self, rhs)
    }

    #[inline(always)]
    fn algebraic_sub(self, rhs: Self) -> Self {
        f64::algebraic_sub(self, rhs)
    }

    #[inline(always)]
    fn algebraic_mul(self, rhs: Self) -> Self {
        f64::algebraic_mul(self, rhs)
    }

    #[inline(always)]
    fn kernel_mul_add(self, rhs: Self, addend: Self) -> Self {
        f64::algebraic_add(f64::algebraic_mul(self, rhs), addend)
    }
}

/// Compile-time roots stored in the scalar type used by an FFT plan.
#[doc(hidden)]
pub trait FftRoots<const N: usize>: FftScalar {
    const VALUES: [Complex<Self>; N];

    /// Whether `try_staged` supports this length. Only set above `MAX_LEN`.
    const STAGED: bool = false;

    /// One pass per radix, for lengths beyond the tuned planner.
    fn try_staged<const INVERSE: bool>(
        _input: &[Complex<Self>; N],
        _output: &mut [Complex<Self>; N],
    ) -> bool {
        false
    }

    #[cfg(all(
        feature = "planner-audit-power-eight",
        any(target_arch = "aarch64", target_arch = "x86_64")
    ))]
    fn try_power<const INVERSE: bool>(
        _input: &[Complex<Self>; N],
        _output: &mut [Complex<Self>; N],
    ) -> bool {
        false
    }

    /// Optional native tiled kernel. Other scalar types retain their usual plan.
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    fn try_tiles<const INVERSE: bool, const H: usize, const C: usize>(
        _input: &[Complex<Self>; N],
        _output: &mut [Complex<Self>; N],
    ) -> bool {
        false
    }

    #[cfg(feature = "planner-audit-padded")]
    #[doc(hidden)]
    fn try_padded<const INVERSE: bool>(
        _input: &[Complex<Self>; N],
        _output: &mut [Complex<Self>; N],
    ) -> bool {
        false
    }

    /// Rader with a zero-padded convolution. Only f32 on SSE2 uses it.
    #[cfg(target_arch = "x86_64")]
    fn try_padded_rader<const INVERSE: bool>(
        _input: &[Complex<Self>; N],
        _output: &mut [Complex<Self>; N],
    ) -> bool {
        false
    }

    // The concrete scalar impls also have roots for the inner length.
    fn try_interleaved_rader<const INVERSE: bool>(
        _input: &[Complex<Self>; N],
        _output: &mut [Complex<Self>; N],
    ) -> bool {
        false
    }

    /// Real parts stored contiguously for vector twiddle loads.
    const ROOT_RE: [Self; N] = {
        let mut values = [Self::VALUES[0].re; N];
        let mut i = 0;
        while i < N {
            values[i] = Self::VALUES[i].re;
            i += 1;
        }
        values
    };

    /// Imaginary parts stored contiguously for vector twiddle loads.
    const ROOT_IM: [Self; N] = {
        let mut values = [Self::VALUES[0].im; N];
        let mut i = 0;
        while i < N {
            values[i] = Self::VALUES[i].im;
            i += 1;
        }
        values
    };
}

// Stable Rust cannot use { N - 1 } as a const argument. Resolve the
// function pointer *inside* const evaluation so even debug builds only
// instantiate the selected convolution, not every arm of a runtime match.
macro_rules! rader_kernel {
    ($($slot:literal),*) => {
        const {
            type Kernel<T, const P: usize> = fn(&[Complex<T>; P], &mut [Complex<T>; P]);
            match RADER_PLANS.slot[N] {
                $($slot => Some(Rader::<N, INVERSE>::convolve::<Self, { RADER_PLANS.inner[$slot] }> as Kernel<Self, N>),)*
                _ => None,
            }
        }
    };
}

macro_rules! impl_fft_roots {
    ($scalar:ty, $narrow:ident $(, $padded:item)?) => {
        impl<const N: usize> FftRoots<N> for $scalar {
            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            const STAGED: bool = N > MAX_LEN
                && interleaved::native::tiled::staged::plan(
                    N,
                    <Self::Simd as SimdBackend<Self>>::LANES,
                    size_of::<Complex<Self>>(),
                )
                .is_some();

            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            #[inline(always)]
            fn try_staged<const INVERSE: bool>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) -> bool {
                use interleaved::native::tiled::staged::Staged;
                <Self as Staged>::staged::<N, INVERSE>(input, output);
                true
            }

            #[cfg(all(
                feature = "planner-audit-power-eight",
                any(target_arch = "aarch64", target_arch = "x86_64")
            ))]
            #[inline(always)]
            fn try_power<const INVERSE: bool>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) -> bool {
                interleaved::native::tiled::power::transform::<
                    Self,
                    Self::Simd,
                    N,
                    INVERSE,
                    { <Self::Simd as SimdBackend<Self>>::LANES },
                >(input, output);
                true
            }
            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            #[inline(always)]
            fn try_tiles<const INVERSE: bool, const H: usize, const C: usize>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) -> bool {
                use interleaved::native::tiled::{tile_width, transform};
                let Some(width) =
                    (const { tile_width(H, C, <Self::Simd as SimdBackend<Self>>::LANES) })
                else {
                    return false;
                };
                #[cfg(all(
                    target_arch = "x86_64",
                    target_feature = "avx",
                    not(feature = "simd-audit-sse2")
                ))]
                if width < <Self::Simd as SimdBackend<Self>>::LANES {
                    transform::<
                        Self,
                        simd::sse2::$narrow,
                        N,
                        INVERSE,
                        H,
                        C,
                        { <simd::sse2::$narrow as SimdBackend<Self>>::LANES },
                    >(input, output);
                    return true;
                }
                debug_assert_eq!(width, <Self::Simd as SimdBackend<Self>>::LANES);
                transform::<
                    Self,
                    Self::Simd,
                    N,
                    INVERSE,
                    H,
                    C,
                    { <Self::Simd as SimdBackend<Self>>::LANES },
                >(input, output);
                true
            }

            $($padded)?

            #[cfg(feature = "planner-audit-padded")]
            #[inline(always)]
            fn try_padded<const INVERSE: bool>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) -> bool {
                use interleaved::padded;
                let Some(run) = (const {
                    type Kernel<S, const P: usize> = fn(&[Complex<S>; P], &mut [Complex<S>; P]);
                    match padded::length(N) {
                        Some(256) => {
                            Some(padded::apply::<Self, N, INVERSE, 256> as Kernel<Self, N>)
                        }
                        Some(320) => {
                            Some(padded::apply::<Self, N, INVERSE, 320> as Kernel<Self, N>)
                        }
                        Some(360) => {
                            Some(padded::apply::<Self, N, INVERSE, 360> as Kernel<Self, N>)
                        }
                        Some(384) => {
                            Some(padded::apply::<Self, N, INVERSE, 384> as Kernel<Self, N>)
                        }
                        Some(448) => {
                            Some(padded::apply::<Self, N, INVERSE, 448> as Kernel<Self, N>)
                        }
                        _ => None,
                    }
                }) else {
                    return false;
                };
                run(input, output);
                true
            }

            #[inline(always)]
            fn try_interleaved_rader<const INVERSE: bool>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) -> bool {
                let Some(run) = rader_kernel!(
                    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21,
                    22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41,
                    42, 43, 44, 45, 46, 47
                ) else {
                    return false;
                };
                run(input, output);
                true
            }

            const VALUES: [Complex<$scalar>; N] = {
                let mut values = [Complex::new(0.0 as $scalar, 0.0 as $scalar); N];
                let mut i = 0;
                while i < N {
                    let root = Roots::<N>::VALUES[i];
                    values[i] = Complex::new(root.re as $scalar, root.im as $scalar);
                    i += 1;
                }
                values
            };
        }
    };
}

impl_fft_roots!(
    f32,
    F32,
    #[cfg(target_arch = "x86_64")]
    fn try_padded_rader<const INVERSE: bool>(
        input: &[Complex<f32>; N],
        output: &mut [Complex<f32>; N],
    ) -> bool {
        // Select before instantiation, since other lengths have no kernel.
        type Kernel<const P: usize> = fn(&[Complex<f32>; P], &mut [Complex<f32>; P]);
        let run = const {
            if planner::padded_rader(N) {
                Some(Rader::<N, INVERSE>::padded_f32::<{ planner::PADDED_RADER }> as Kernel<N>)
            } else {
                None
            }
        };
        let Some(run) = run else {
            return false;
        };
        run(input, output);
        true
    }
);
impl_fft_roots!(f64, F64);

#[inline(always)]
fn scalar_twiddle<const N: usize, const INVERSE: bool, T: FftRoots<N>>(power: usize) -> Complex<T> {
    let index = power % N;
    Complex::new(
        <T as FftRoots<N>>::ROOT_RE[index],
        if INVERSE {
            <T as FftRoots<N>>::ROOT_IM[index]
        } else {
            -<T as FftRoots<N>>::ROOT_IM[index]
        },
    )
}

// Roots are computed at compile time. The direction only changes their sign.
struct Roots<const N: usize>;

impl<const N: usize> Roots<N> {
    const VALUES: [Complex<f64>; N] = {
        const { assert!(N >= 1, "FFT root table requires N >= 1") };
        let mut roots = [Complex::new(0.0, 0.0); N];
        let mut i = 0;
        while i < N {
            let angle = core::f64::consts::TAU * i as f64 / N as f64;
            roots[i] = Complex::new(trig_const::cos(angle), trig_const::sin(angle));
            i += 1;
        }
        roots
    };
}
