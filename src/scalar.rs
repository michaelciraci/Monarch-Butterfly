//! The scalar types that transforms accept.
use crate::simd::{self, SimdBackend};
use crate::statics::Statics;
use num_traits::{Float, FloatConst};

/// The precision of a transform: `f32` or `f64`.
///
/// Generic code needs this bound to call [`fft`](crate::fft) and
/// [`ifft`](crate::ifft). Other crates cannot implement it.
///
/// ```
/// use monarch_butterfly::{fft, Complex, FftScalar};
///
/// /// The energy in each bin.
/// fn power<T: FftScalar>(input: &[Complex<T>; 64]) -> [T; 64] {
///     let mut spectrum = [Complex::new(T::zero(), T::zero()); 64];
///     fft::<64, T>(input, &mut spectrum);
///     spectrum.map(|bin| bin.norm_sqr())
/// }
/// assert_eq!(power(&[Complex::new(1.0_f32, 0.0); 64])[0], 4096.0);
/// ```
pub trait FftScalar: Arithmetic + Float + FloatConst {}

impl FftScalar for f32 {}
impl FftScalar for f64 {}

/// What the kernels need from a scalar. It is public only as a supertrait of
/// `FftScalar`, and other crates cannot name it.
pub trait Arithmetic: Statics + Float {
    const HALF: Self;
    const SQRT3_OVER_2: Self;
    type Simd: SimdBackend<Self>;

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

impl Arithmetic for f32 {
    const HALF: Self = 0.5;
    const SQRT3_OVER_2: Self = (trig_const::sqrt(3.0) / 2.0) as f32;
    type Simd = simd::F32;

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
