//! Samples as they are in memory, with both parts next to each other.
use super::{ComplexVector, Vector};
use crate::FftScalar;
use core::ops::{Add, Sub};
use num_complex::Complex;

/// One register of samples.
#[derive(Clone, Copy)]
pub(crate) struct Interleaved<T: FftScalar, V: Vector<T> = <T as crate::scalar::Arithmetic>::Simd>(
    pub(crate) V,
    core::marker::PhantomData<T>,
);

#[inline(always)]
pub(crate) fn load<T: FftScalar, V: Vector<T>, const L: usize>(x: &[Complex<T>]) -> V {
    const { assert!(V::LANES == 2 * L) }
    V::load(super::parts(x))
}

#[inline(always)]
pub(crate) fn store<T: FftScalar, V: Vector<T>, const L: usize>(
    value: Interleaved<T, V>,
    out: &mut [Complex<T>],
) {
    const { assert!(V::LANES == 2 * L) }
    V::store(super::parts_mut(out), value.0)
}

impl<T: FftScalar, V: Vector<T>> Interleaved<T, V> {
    #[inline(always)]
    pub(crate) fn new(value: V) -> Self {
        Self(value, core::marker::PhantomData)
    }

    /// Multiply by roots whose parts are repeated across each pair of lanes.
    #[inline(always)]
    pub(crate) fn product(self, re: V, im: V) -> Self {
        self.signed_product(re, im.negate_alternate::<true>())
    }

    /// Multiply by roots in the rows of `spread`.
    #[inline(always)]
    pub(crate) fn signed_product(self, re: V, im: V) -> Self {
        Self::new(self.0.mul_add(re, self.0.swap_parts() * im))
    }
}

impl<T: FftScalar, V: Vector<T>> Add for Interleaved<T, V> {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self::new(self.0 + rhs.0)
    }
}
impl<T: FftScalar, V: Vector<T>> Sub for Interleaved<T, V> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.0 - rhs.0)
    }
}

impl<T: FftScalar, V: Vector<T>> ComplexVector for Interleaved<T, V> {
    type Scalar = T;
    const SPLIT: bool = false;
    const FUSED: bool = super::X86_FMA || crate::simd::ARM;
    #[inline(always)]
    fn turn<const INVERSE: bool>(self) -> Self {
        Self::new(self.0.swap_parts().negate_alternate::<INVERSE>())
    }
    #[inline(always)]
    fn scaled(self, factor: T) -> Self {
        Self::new(self.0 * V::splat(factor))
    }
    #[inline(always)]
    fn mul_add(self, factor: T, acc: Self) -> Self {
        Self::new(self.0.mul_add(V::splat(factor), acc.0))
    }
    #[inline(always)]
    fn mul_root(self, root: Complex<T>) -> Self {
        self.product(V::splat(root.re), V::splat(root.im))
    }
    /// The constant factors absorb the signs of the turn.
    #[inline(always)]
    fn turned_sum<const INVERSE: bool, const K: usize>(
        values: &[Self; K],
        roots: &[Complex<T>; K],
    ) -> Self {
        let signed = |factor: T| V::splat(factor).negate_alternate::<INVERSE>();
        let mut sum = values[0].0.swap_parts() * signed(roots[0].im);
        for j in 1..K {
            sum = values[j].0.swap_parts().mul_add(signed(roots[j].im), sum);
        }
        Self::new(sum)
    }
    #[inline(always)]
    fn turned_mul_add<const INVERSE: bool>(self, factor: T, acc: Self) -> [Self; 2] {
        let swapped = self.0.swap_parts();
        [factor, -factor].map(|f| {
            let signed = V::splat(f).negate_alternate::<INVERSE>();
            Self::new(swapped.mul_add(signed, acc.0))
        })
    }
}
