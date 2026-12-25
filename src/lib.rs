#![no_std]

//! Fixed-size FFTs. The planner selects a kernel at compile time.
//!
//! Lengths from 1 to 200 are always supported. Above 200, `f32` and `f64`
//! transforms on AArch64 and x86-64 support every length up to 1,000 and nearly
//! all longer ones. Any other length is a compile error.
//!
//! Interleaved kernels operate directly on complex samples. Split kernels
//! work with separate real and imaginary arrays.

#[cfg(all(
    feature = "planner-audit-composite",
    any(target_arch = "aarch64", target_arch = "x86_64")
))]
#[doc(hidden)]
pub use interleaved::native::tiled::staged::{plan, Staged};

mod factors;
mod interleaved;
mod kernels;
mod planner;
mod simd;

use kernels::{cyclic, Rader};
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
/// // The first length without a plan.
/// let input = [Complex::new(0.0_f32, 0.0); 2879];
/// let mut output = input;
/// monarch_butterfly::fft::<2879, _>(&input, &mut output);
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

    /// Multiplies and adds with one rounding, in hardware where possible.
    #[allow(clippy::disallowed_methods)] // The only fallback for other scalars.
    fn fused_mul_add(self, b: Self, c: Self) -> Self {
        self.mul_add(b, c)
    }

    /// Multiplies and adds. f32 fuses when the target can, and f64 is relaxed.
    fn kernel_mul_add(self, rhs: Self, addend: Self) -> Self {
        simd::mul_add(self, rhs, addend)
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

    simd::fused_mul_add!(
        _mm_fmadd_ss,
        _mm_set_ss,
        _mm_cvtss_f32,
        vfmas_lane_f32,
        vdup_n_f32
    );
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

    simd::fused_mul_add!(
        _mm_fmadd_sd,
        _mm_set_sd,
        _mm_cvtsd_f64,
        vfmad_lane_f64,
        vdup_n_f64
    );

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

    /// Whether the staged engine runs this length.
    const STAGED: bool = false;

    /// One pass per radix, for lengths beyond the tuned planner.
    fn try_staged<const INVERSE: bool>(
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

    /// Rader with a zero-padded convolution, for x86 without FMA.
    #[cfg(target_arch = "x86_64")]
    fn try_padded_rader<const INVERSE: bool>(
        _input: &[Complex<Self>; N],
        _output: &mut [Complex<Self>; N],
    ) -> bool {
        false
    }

    /// Direct prime transform with compact coefficient tables.
    fn try_cyclic<const INVERSE: bool>(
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
    ($scalar:ty, $narrow:ident) => {
        impl<const N: usize> FftRoots<N> for $scalar {
            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            const STAGED: bool = planner::prefer_staged(
                N,
                <Self::Simd as SimdBackend<Self>>::LANES,
                size_of::<Self>(),
            ) && interleaved::native::tiled::staged::plan(
                N,
                <Self as interleaved::native::tiled::staged::Staged>::LANES,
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
                #[cfg(all(target_arch = "x86_64", target_feature = "avx"))]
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

            #[cfg(target_arch = "x86_64")]
            fn try_padded_rader<const INVERSE: bool>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) -> bool {
                // Select before instantiation, since other lengths have no kernel.
                const M: usize = planner::PADDED_RADER;
                type Kernel<const P: usize> =
                    fn(&[Complex<$scalar>; P], &mut [Complex<$scalar>; P]);
                let run = const {
                    if planner::padded_rader(N) {
                        Some(
                            (|input, output| {
                                // Round only after normalizing in f64.
                                let kernel = const {
                                    let table = Rader::<N, INVERSE>::padded_kernel::<M>();
                                    let mut out = [Complex::new(0.0 as $scalar, 0.0 as $scalar); M];
                                    let mut i = 0;
                                    while i < M {
                                        out[i] = Complex::new(
                                            table[i].re as $scalar,
                                            table[i].im as $scalar,
                                        );
                                        i += 1;
                                    }
                                    &{ out }
                                };
                                Rader::<N, INVERSE>::padded::<$scalar, M>(input, output, kernel);
                            }) as Kernel<N>,
                        )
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

            #[inline(always)]
            fn try_cyclic<const INVERSE: bool>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) -> bool {
                // Select before instantiation, since the tables need a prime.
                type Kernel<const P: usize> =
                    fn(&[Complex<$scalar>; P], &mut [Complex<$scalar>; P]);
                let run = const {
                    if planner::supports_cyclic(N) {
                        Some(
                            (|input, output| {
                                let roots = const { &cyclic::roots::<$scalar, N>() };
                                cyclic::transform::<$scalar, N, INVERSE>(input, output, roots);
                            }) as Kernel<N>,
                        )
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

impl_fft_roots!(f32, F32);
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
