//! Compile-time backend selection. AVX can use SSE2 for narrow tails.
use crate::FftScalar;
use num_complex::Complex;

/// Low-level vector operations used by FFT butterfly kernels.
///
/// This is public only because it appears in the hidden `FftScalar` extension
/// point. Downstream scalar implementations can use `ScalarBackend<T>`.
#[doc(hidden)]
pub trait SimdBackend<T: FftScalar> {
    type Vector: Copy;
    const LANES: usize;

    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx",
        not(feature = "simd-audit-sse2")
    ))]
    /// A narrower backend for a partial vector. The default leaves the
    /// remainder to the scalar loop. The marker carries only a type.
    #[inline(always)]
    fn narrow() -> core::marker::PhantomData<impl SimdBackend<T>>
    where
        Self: Sized,
    {
        core::marker::PhantomData::<Self>
    }

    /// # Safety
    /// `ptr` must point to at least `LANES` initialized, readable values
    /// aligned for `T`. No additional vector alignment is required.
    unsafe fn load(ptr: *const T) -> Self::Vector;

    /// Multiply four interleaved samples by -i (forward) or i (inverse).
    #[inline(always)]
    fn rotate4<const INVERSE: bool>(row: [Complex<T>; 4]) -> [Complex<T>; 4] {
        row.map(|x| {
            if INVERSE {
                Complex::new(-x.im, x.re)
            } else {
                Complex::new(x.im, -x.re)
            }
        })
    }

    /// Transpose four interleaved rows, keeping real and imaginary parts together.
    #[inline(always)]
    fn transpose4(rows: [[Complex<T>; 4]; 4]) -> [[Complex<T>; 4]; 4] {
        core::array::from_fn(|i| core::array::from_fn(|j| rows[j][i]))
    }

    /// # Safety
    /// `ptr` must be valid for writing `LANES` consecutive values aligned
    /// for `T`. The destination may be uninitialized.
    unsafe fn store(ptr: *mut T, value: Self::Vector);
    fn splat(value: T) -> Self::Vector;
    fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector;
    fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector;
    fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector;
    fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector;
    fn reverse_lanes(value: Self::Vector) -> Self::Vector;
}

/// Scalar multiply-add for butterflies and vector tails. x86 without FMA would
/// turn a fused operation into a library call costing several nanoseconds, so
/// it multiplies and then adds, as the vector backends do there.
#[inline(always)]
pub(crate) fn mul_add<T: FftScalar>(a: T, b: T, c: T) -> T {
    if cfg!(all(
        any(target_arch = "x86", target_arch = "x86_64"),
        not(target_feature = "fma")
    )) {
        a * b + c
    } else {
        a.mul_add(b, c)
    }
}

/// One-lane backend used on unsupported architectures and by downstream
/// `FftScalar` implementations that do not provide a vector backend.
#[doc(hidden)]
pub struct ScalarBackend<T>(core::marker::PhantomData<T>);

impl<T: FftScalar> SimdBackend<T> for ScalarBackend<T> {
    type Vector = [T; 1];
    const LANES: usize = 1;

    #[inline(always)]
    unsafe fn load(ptr: *const T) -> Self::Vector {
        // SAFETY: The caller guarantees one initialized scalar is available.
        [unsafe { ptr.read() }]
    }

    #[inline(always)]
    unsafe fn store(ptr: *mut T, value: Self::Vector) {
        // SAFETY: The caller guarantees one writable scalar is available.
        unsafe { ptr.write(value[0]) };
    }

    #[inline(always)]
    fn splat(value: T) -> Self::Vector {
        [value]
    }

    #[inline(always)]
    fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        [a[0] + b[0]]
    }

    #[inline(always)]
    fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        [a[0] - b[0]]
    }

    #[inline(always)]
    fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        [a[0] * b[0]]
    }

    #[inline(always)]
    fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
        [mul_add(a[0], b[0], c[0])]
    }

    #[inline(always)]
    fn reverse_lanes(value: Self::Vector) -> Self::Vector {
        value
    }
}

#[cfg(target_arch = "aarch64")]
mod neon;
#[cfg(target_arch = "aarch64")]
pub(crate) use neon::{F32, F64};

#[cfg(target_arch = "x86_64")]
pub(crate) mod sse2;
#[cfg(all(
    target_arch = "x86_64",
    any(feature = "simd-audit-sse2", not(target_feature = "avx"))
))]
pub(crate) use sse2::{F32, F64};

// Select wide vectors only when the compilation target guarantees AVX.
#[cfg(all(
    target_arch = "x86_64",
    not(feature = "simd-audit-sse2"),
    target_feature = "avx"
))]
mod avx;
#[cfg(all(
    target_arch = "x86_64",
    not(feature = "simd-audit-sse2"),
    target_feature = "avx"
))]
pub(crate) use avx::{F32, F64};

#[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
pub(crate) type F32 = ScalarBackend<f32>;
#[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
pub(crate) type F64 = ScalarBackend<f64>;

// The AVX-only benchmark separates vector width from fused arithmetic.
// SSE2 overrides both features when all audit switches are enabled.
#[cfg(target_arch = "x86_64")]
pub(crate) const USE_FMA: bool = cfg!(all(
    target_feature = "avx",
    target_feature = "fma",
    not(feature = "simd-audit-sse2"),
    any(not(feature = "simd-audit-avx"), feature = "simd-audit-fma")
));

#[cfg(all(
    test,
    target_arch = "x86_64",
    not(feature = "simd-audit-sse2"),
    target_feature = "avx"
))]
mod avx_audit_tests {
    use super::SimdBackend;
    #[test]
    fn multiply_add_respects_target_and_override() {
        let a32 = 1.0_f32 + f32::EPSILON;
        let b32 = 1.0_f32 - f32::EPSILON;
        let a64 = 1.0_f64 + f64::EPSILON;
        let b64 = 1.0_f64 - f64::EPSILON;
        let mut out32 = [0.0_f32; 8];
        let mut out64 = [0.0_f64; 4];
        // SAFETY: the arrays have the full lane counts and AVX is enabled.
        unsafe {
            let value = super::F32::mul_add(
                super::F32::splat(a32),
                super::F32::splat(b32),
                super::F32::splat(-1.0),
            );
            super::F32::store(out32.as_mut_ptr(), value);
            let value = super::F64::mul_add(
                super::F64::splat(a64),
                super::F64::splat(b64),
                super::F64::splat(-1.0),
            );
            super::F64::store(out64.as_mut_ptr(), value);
        }
        assert_ne!(a32.mul_add(b32, -1.0), 0.0);
        assert_ne!(a64.mul_add(b64, -1.0), 0.0);
        if cfg!(target_feature = "fma")
            && (!cfg!(feature = "simd-audit-avx") || cfg!(feature = "simd-audit-fma"))
        {
            assert_eq!(out32, [a32.mul_add(b32, -1.0); 8]);
            assert_eq!(out64, [a64.mul_add(b64, -1.0); 4]);
        } else {
            assert_eq!(out32, [0.0; 8]);
            assert_eq!(out64, [0.0; 4]);
        }
    }

    #[test]
    fn reverses_all_lanes() {
        let f32_input = [0.0_f32, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0];
        let f64_input = [0.0_f64, 1.0, 2.0, 3.0];
        let mut f32_output = [0.0; 8];
        let mut f64_output = [0.0; 4];
        // SAFETY: AVX is enabled and both arrays contain the full lane count.
        unsafe {
            let value = super::F32::load(f32_input.as_ptr());
            super::F32::store(f32_output.as_mut_ptr(), super::F32::reverse_lanes(value));
            let value = super::F64::load(f64_input.as_ptr());
            super::F64::store(f64_output.as_mut_ptr(), super::F64::reverse_lanes(value));
        }
        assert_eq!(f32_output, [7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 1.0, 0.0]);
        assert_eq!(f64_output, [3.0, 2.0, 1.0, 0.0]);
    }
}

#[cfg(all(
    test,
    target_arch = "x86_64",
    any(feature = "simd-audit-sse2", not(target_feature = "avx"))
))]
mod avx_audit_fallback_tests {
    use super::SimdBackend;

    #[test]
    fn generic_target_keeps_sse2_lanes() {
        assert_eq!(<super::F32 as SimdBackend<f32>>::LANES, 4);
        assert_eq!(<super::F64 as SimdBackend<f64>>::LANES, 2);
    }
}
