use crate::simd::{self, Vector};
use crate::statics::Statics;
use num_traits::{Float, FloatConst};

/// `f32` or `f64`. Generic code needs this bound to call [`fft`](crate::fft).
pub trait FftScalar: Arithmetic + Float + FloatConst {}

impl FftScalar for f32 {}
impl FftScalar for f64 {}

/// What the kernels need from a scalar. Other crates cannot name it.
pub trait Arithmetic: Statics + Float {
    const HALF: Self;
    const SQRT3_OVER_2: Self;
    type Simd: Vector<Self>;
    /// At most four complex samples for short two-pass matrices.
    type Compact: Vector<Self>;

    /// These let the compiler reorder operations, for f64 only.
    fn algebraic_add(self, rhs: Self) -> Self {
        self + rhs
    }

    fn algebraic_sub(self, rhs: Self) -> Self {
        self - rhs
    }

    fn algebraic_mul(self, rhs: Self) -> Self {
        self * rhs
    }

    /// `self * b + c`. Overridden with one rounding on targets that have an
    /// instruction for it. `Float::mul_add` would run in software on the others.
    #[inline(always)]
    fn fused_mul_add(self, b: Self, c: Self) -> Self {
        self * b + c
    }
}

impl Arithmetic for f32 {
    const HALF: Self = 0.5;
    const SQRT3_OVER_2: Self = (trig_const::sqrt(3.0) / 2.0) as f32;
    type Simd = simd::F32;
    type Compact = simd::CompactF32;

    simd::fused_mul_add!(
        _mm_fmadd_ss,
        _mm_set_ss,
        _mm_cvtss_f32,
        vfmas_lane_f32,
        vdup_n_f32
    );
}

impl Arithmetic for f64 {
    const HALF: Self = 0.5;
    const SQRT3_OVER_2: Self = trig_const::sqrt(3.0) / 2.0;
    type Simd = simd::F64;
    type Compact = Self::Simd;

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
