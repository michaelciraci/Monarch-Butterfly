//! Vectors of complex samples, the values that every butterfly works on.
use super::SimdBackend;
use crate::FftScalar;
use core::marker::PhantomData;
use core::ops::{Add, Mul, Sub};
use num_complex::Complex;
use num_traits::One;

/// Complex samples with elementwise `+` and `-`. All lanes of a butterfly use
/// the same coefficients.
pub(crate) trait ComplexVector: Copy + Add<Output = Self> + Sub<Output = Self> {
    type Scalar: FftScalar;
    /// Whether butterflies should fold sign changes and scales into fused
    /// multiply-adds. That takes fewer instructions but more registers.
    const FUSED: bool = false;
    /// Whether a turn costs a sign change that a constant factor can absorb.
    const SIGNED: bool = false;

    /// Multiply by -i, or by i for the inverse.
    fn turn<const INVERSE: bool>(self) -> Self;
    fn scaled(self, factor: Self::Scalar) -> Self;
    /// `self * factor + acc`.
    fn mul_add(self, factor: Self::Scalar, acc: Self) -> Self;
    fn mul_root(self, root: Complex<Self::Scalar>) -> Self;
    /// `self.turn() * factor`.
    #[inline(always)]
    fn turned_scaled<const INVERSE: bool>(self, factor: Self::Scalar) -> Self {
        self.turn::<INVERSE>().scaled(factor)
    }
    /// `self.turn() * factor + acc`.
    #[inline(always)]
    fn turned_add<const INVERSE: bool>(self, factor: Self::Scalar, acc: Self) -> Self {
        self.turn::<INVERSE>().mul_add(factor, acc)
    }
    /// `self + x` and `self - x`, where x is `other.turn()`.
    #[inline(always)]
    fn add_turned<const INVERSE: bool>(self, other: Self) -> [Self; 2] {
        if Self::FUSED {
            return other.turned_mul_add::<INVERSE>(Self::Scalar::one(), self);
        }
        let x = other.turn::<INVERSE>();
        [self + x, self - x]
    }
    /// `acc + x` and `acc - x`, where x is `self.turn() * factor`.
    #[inline(always)]
    fn turned_mul_add<const INVERSE: bool>(self, factor: Self::Scalar, acc: Self) -> [Self; 2] {
        let turned = self.turn::<INVERSE>();
        [turned.mul_add(factor, acc), turned.mul_add(-factor, acc)]
    }
}

/// Real and imaginary parts in separate registers.
pub(crate) struct Pack<T: FftScalar, B: SimdBackend<T>> {
    pub(crate) re: B,
    pub(crate) im: B,
    scalar: PhantomData<T>,
}

impl<T: FftScalar, B: SimdBackend<T>> Pack<T, B> {
    #[inline(always)]
    pub(crate) fn new(re: B, im: B) -> Self {
        Self {
            re,
            im,
            scalar: PhantomData,
        }
    }
}

// Derived versions would also ask for `T: Copy`.
impl<T: FftScalar, B: SimdBackend<T>> Copy for Pack<T, B> {}
impl<T: FftScalar, B: SimdBackend<T>> Clone for Pack<T, B> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T: FftScalar, B: SimdBackend<T>> Add for Pack<T, B> {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}
impl<T: FftScalar, B: SimdBackend<T>> Sub for Pack<T, B> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}
/// The complex product, lane by lane.
impl<T: FftScalar, B: SimdBackend<T>> Mul for Pack<T, B> {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.im.neg_mul_add(rhs.im, self.re * rhs.re),
            self.im.mul_add(rhs.re, self.re * rhs.im),
        )
    }
}

impl<T: FftScalar, B: SimdBackend<T>> ComplexVector for Pack<T, B> {
    type Scalar = T;
    // On x86, with half as many registers, this gained nothing.
    const FUSED: bool = cfg!(target_arch = "aarch64");

    // A turn only swaps the parts, so a plain sum is as short as a fused one.
    #[inline(always)]
    fn add_turned<const INVERSE: bool>(self, other: Self) -> [Self; 2] {
        let x = other.turn::<INVERSE>();
        [self + x, self - x]
    }
    #[inline(always)]
    fn turn<const INVERSE: bool>(self) -> Self {
        let neg = |v| B::splat(-T::zero()) - v;
        if INVERSE {
            Self::new(neg(self.im), self.re)
        } else {
            Self::new(self.im, neg(self.re))
        }
    }
    #[inline(always)]
    fn scaled(self, factor: T) -> Self {
        let f = B::splat(factor);
        Self::new(self.re * f, self.im * f)
    }
    #[inline(always)]
    fn mul_add(self, factor: T, acc: Self) -> Self {
        let f = B::splat(factor);
        Self::new(self.re.mul_add(f, acc.re), self.im.mul_add(f, acc.im))
    }
    #[inline(always)]
    fn mul_root(self, root: Complex<T>) -> Self {
        self * Self::new(B::splat(root.re), B::splat(root.im))
    }
}
