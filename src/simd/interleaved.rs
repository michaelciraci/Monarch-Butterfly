//! Samples as they are in memory, with both parts next to each other.
use super::{ComplexVector, Vector};
use crate::FftScalar;
use core::ops::{Add, Sub};
use num_complex::Complex;

/// One register of samples. FUSED asks for `ComplexVector::FUSED`.
#[derive(Clone, Copy)]
pub(crate) struct Interleaved<T: FftScalar, const FUSED: bool>(pub(crate) T::Simd);

#[inline(always)]
pub(crate) fn load<T: FftScalar, const L: usize>(x: &[Complex<T>]) -> T::Simd {
    const { assert!(T::Simd::LANES == 2 * L) }
    let x: &[_; L] = x.first_chunk().unwrap();
    // SAFETY: The array of repr(C) pairs fills one register.
    unsafe { T::Simd::load(x.as_ptr().cast()) }
}

#[inline(always)]
pub(crate) fn store<T: FftScalar, const L: usize, const FUSED: bool>(
    value: Interleaved<T, FUSED>,
    out: &mut [Complex<T>],
) {
    const { assert!(T::Simd::LANES == 2 * L) }
    let out: &mut [_; L] = out.first_chunk_mut().unwrap();
    // SAFETY: A register fills exactly L repr(C) pairs.
    unsafe { T::Simd::store(out.as_mut_ptr().cast(), value.0) }
}

impl<T: FftScalar, const FUSED: bool> Interleaved<T, FUSED> {
    /// Multiply by roots whose parts are repeated across each pair of lanes.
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
    const FUSED: bool = FUSED && (super::X86_FMA || cfg!(target_arch = "aarch64"));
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
