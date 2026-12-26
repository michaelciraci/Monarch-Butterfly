//! The scalar types that transforms accept.
use crate::simd::{self, SimdBackend};
use crate::statics::Statics;
use num_traits::{Float, FloatConst};

/// Scalar operations required by the fixed-size FFT kernels. Only f32 and f64
/// implement it, and `Statics` keeps other crates from adding more.
#[doc(hidden)]
pub trait FftScalar: Statics + Float + FloatConst {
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
    #[allow(clippy::disallowed_methods)] // The only fallback for targets without FMA.
    fn fused_mul_add(self, b: Self, c: Self) -> Self {
        self.mul_add(b, c)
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
}
