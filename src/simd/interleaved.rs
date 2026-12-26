//! Complex samples next to their imaginary parts, as they are in memory.
use super::{ComplexVector, SimdBackend};
use crate::FftScalar;
use core::ops::{Add, Sub};
use num_complex::Complex;

/// One register, which holds half as many samples as it has lanes. FUSED is
/// `ComplexVector::FUSED` on targets with FMA.
pub(crate) struct Interleaved<T: FftScalar, const FUSED: bool>(pub(crate) T::Simd);

impl<T: FftScalar, const FUSED: bool> Copy for Interleaved<T, FUSED> {}
impl<T: FftScalar, const FUSED: bool> Clone for Interleaved<T, FUSED> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T: FftScalar, const FUSED: bool> Interleaved<T, FUSED> {
    /// Multiply by roots whose parts are repeated across each pair of lanes. The
    /// signs go into the roots, where they cost nothing if those are constants.
    #[inline(always)]
    pub(crate) fn product(self, re: T::Simd, im: T::Simd) -> Self {
        self.signed_product(re, im.negate_alternate::<true>())
    }

    /// Multiply by roots in the rows of `spread`.
    #[inline(always)]
    pub(crate) fn signed_product(self, re: T::Simd, im: T::Simd) -> Self {
        Self(self.0.mul_add(re, self.0.swap_parts() * im))
    }
}

impl<T: FftScalar, const FUSED: bool> Add for Interleaved<T, FUSED> {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self(self.0 + rhs.0)
    }
}
impl<T: FftScalar, const FUSED: bool> Sub for Interleaved<T, FUSED> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self(self.0 - rhs.0)
    }
}

impl<T: FftScalar, const FUSED: bool> ComplexVector for Interleaved<T, FUSED> {
    type Scalar = T;
    const FUSED: bool = FUSED && (super::USE_FMA || cfg!(target_arch = "aarch64"));
    const SIGNED: bool = true;
    #[inline(always)]
    fn turn<const INVERSE: bool>(self) -> Self {
        Self(self.0.swap_parts().negate_alternate::<INVERSE>())
    }
    #[inline(always)]
    fn scaled(self, factor: T) -> Self {
        Self(self.0 * T::Simd::splat(factor))
    }
    #[inline(always)]
    fn mul_add(self, factor: T, acc: Self) -> Self {
        Self(self.0.mul_add(T::Simd::splat(factor), acc.0))
    }
    #[inline(always)]
    fn mul_root(self, root: Complex<T>) -> Self {
        self.product(T::Simd::splat(root.re), T::Simd::splat(root.im))
    }
    #[inline(always)]
    fn turned_scaled<const INVERSE: bool>(self, factor: T) -> Self {
        Self(self.0.swap_parts() * T::Simd::splat(factor).negate_alternate::<INVERSE>())
    }
    #[inline(always)]
    fn turned_add<const INVERSE: bool>(self, factor: T, acc: Self) -> Self {
        let signed = T::Simd::splat(factor).negate_alternate::<INVERSE>();
        Self(self.0.swap_parts().mul_add(signed, acc.0))
    }
    #[inline(always)]
    fn turned_mul_add<const INVERSE: bool>(self, factor: T, acc: Self) -> [Self; 2] {
        // The signs of the turn go into the constant.
        let swapped = self.0.swap_parts();
        [factor, -factor].map(
            #[inline(always)]
            |f| {
                let signed = T::Simd::splat(f).negate_alternate::<INVERSE>();
                Self(swapped.mul_add(signed, acc.0))
            },
        )
    }
}
