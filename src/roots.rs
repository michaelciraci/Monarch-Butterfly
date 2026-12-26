//! Root tables, and the kernels that need a concrete scalar type.
//!
//! Some kernels use roots of another length, such as N - 1 for Rader. Stable
//! Rust only allows that where the scalar is concrete, so [`FftRoots`] is
//! implemented per scalar and the `run_` methods start those kernels here.
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
use crate::planner;
use crate::planner::RADER_PLANS;
use crate::primes::{cyclic, Rader};
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
use crate::{staged, two_pass, SimdBackend};
use crate::{Complex, FftScalar};

/// Compile-time roots stored in the scalar type used by an FFT plan.
#[doc(hidden)]
pub trait FftRoots<const N: usize>: FftScalar {
    const VALUES: [Complex<Self>; N];

    /// Whether the `run_` methods are implemented.
    const CONCRETE: bool = false;

    /// Whether the staged engine runs this length.
    const STAGED: bool = false;

    /// One pass per radix, for lengths beyond the tuned planner.
    fn run_staged<const INVERSE: bool>(
        _input: &[Complex<Self>; N],
        _output: &mut [Complex<Self>; N],
    ) {
        unreachable!()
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
    fn run_padded_rader<const INVERSE: bool>(
        _input: &[Complex<Self>; N],
        _output: &mut [Complex<Self>; N],
    ) {
        unreachable!()
    }

    /// Direct prime transform with compact coefficient tables.
    fn run_cyclic<const INVERSE: bool>(
        _input: &[Complex<Self>; N],
        _output: &mut [Complex<Self>; N],
    ) {
        unreachable!()
    }

    // The concrete scalar impls also have roots for the inner length.
    fn run_rader<const INVERSE: bool>(
        _input: &[Complex<Self>; N],
        _output: &mut [Complex<Self>; N],
    ) {
        unreachable!()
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
                $($slot => Rader::<N, INVERSE>::convolve::<Self, { RADER_PLANS.inner[$slot] }> as Kernel<Self, N>,)*
                _ => panic!("no Rader plan for this length"),
            }
        }
    };
}

macro_rules! impl_fft_roots {
    ($scalar:ty) => {
        impl<const N: usize> FftRoots<N> for $scalar {
            const CONCRETE: bool = true;

            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            const STAGED: bool = planner::prefer_staged(
                N,
                <Self::Simd as SimdBackend<Self>>::LANES,
                size_of::<Self>(),
            ) && staged::plan(
                N,
                <Self as staged::Staged>::LANES,
                size_of::<Complex<Self>>(),
            )
            .is_some();

            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            #[inline(always)]
            fn run_staged<const INVERSE: bool>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) {
                use staged::Staged;
                <Self as Staged>::staged::<N, INVERSE>(input, output);
            }

            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            #[inline(always)]
            fn try_tiles<const INVERSE: bool, const H: usize, const C: usize>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) -> bool {
                use two_pass::tiled::{tile_width, transform};
                let Some(width) =
                    (const { tile_width(H, C, <Self::Simd as SimdBackend<Self>>::LANES) })
                else {
                    return false;
                };
                if width < <Self::Simd as SimdBackend<Self>>::LANES {
                    transform::<
                        Self,
                        <Self::Simd as SimdBackend<Self>>::Narrow,
                        N,
                        INVERSE,
                        H,
                        C,
                        { <<Self::Simd as SimdBackend<Self>>::Narrow as SimdBackend<Self>>::LANES },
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
            fn run_padded_rader<const INVERSE: bool>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) {
                const M: usize = planner::PADDED_RADER;
                // Round only after normalizing in f64.
                let kernel = const {
                    let table = Rader::<N, INVERSE>::padded_kernel::<M>();
                    let mut out = [Complex::new(0.0 as $scalar, 0.0 as $scalar); M];
                    let mut i = 0;
                    while i < M {
                        out[i] = Complex::new(table[i].re as $scalar, table[i].im as $scalar);
                        i += 1;
                    }
                    &{ out }
                };
                Rader::<N, INVERSE>::padded::<$scalar, M>(input, output, kernel);
            }

            #[inline(always)]
            fn run_cyclic<const INVERSE: bool>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) {
                let roots = const { &cyclic::roots::<$scalar, N>() };
                cyclic::transform::<$scalar, N, INVERSE>(input, output, roots);
            }

            #[inline(always)]
            fn run_rader<const INVERSE: bool>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) {
                let run = rader_kernel!(
                    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21,
                    22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41,
                    42, 43, 44, 45, 46, 47
                );
                run(input, output);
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

impl_fft_roots!(f32);
impl_fft_roots!(f64);

#[inline(always)]
pub(crate) fn scalar_twiddle<const N: usize, const INVERSE: bool, T: FftRoots<N>>(
    power: usize,
) -> Complex<T> {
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
pub(crate) struct Roots<const N: usize>;

impl<const N: usize> Roots<N> {
    pub(crate) const VALUES: [Complex<f64>; N] = {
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
