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

    /// These let the compiler reorder and fuse operations.
    fn algebraic_add(self, rhs: Self) -> Self;
    fn algebraic_sub(self, rhs: Self) -> Self;
    fn algebraic_mul(self, rhs: Self) -> Self;

    /// `self * b + c`, which LLVM can fuse. `Float::mul_add` runs in software without
    /// num-traits/std.
    #[inline(always)]
    fn fused_mul_add(self, b: Self, c: Self) -> Self {
        self.algebraic_mul(b).algebraic_add(c)
    }
}

impl Arithmetic for f32 {
    const HALF: Self = 0.5;
    const SQRT3_OVER_2: Self = (trig_const::sqrt(3.0) / 2.0) as f32;
    type Simd = simd::F32;
    type Compact = simd::CompactF32;

    #[inline(always)]
    fn algebraic_add(self, rhs: Self) -> Self {
        f32::algebraic_add(self, rhs)
    }

    #[inline(always)]
    fn algebraic_sub(self, rhs: Self) -> Self {
        f32::algebraic_sub(self, rhs)
    }

    #[inline(always)]
    fn algebraic_mul(self, rhs: Self) -> Self {
        f32::algebraic_mul(self, rhs)
    }
}

impl Arithmetic for f64 {
    const HALF: Self = 0.5;
    const SQRT3_OVER_2: Self = trig_const::sqrt(3.0) / 2.0;
    type Simd = simd::F64;
    type Compact = Self::Simd;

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
