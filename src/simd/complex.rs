//! The values that butterflies work on.
use super::Vector;
use crate::FftScalar;
use core::marker::PhantomData;
use core::ops::{Add, Mul, Sub};
use num_complex::Complex;
use num_traits::One;

/// Public only because `StageVector` names it.
pub trait ComplexVector: Copy + Add<Output = Self> + Sub<Output = Self> {
    type Scalar: FftScalar;
    /// Real and imaginary parts are in separate registers.
    const SPLIT: bool;
    /// Each part is a scalar.
    const ONE_LANE: bool = false;
    /// Whether to fold signs and scales into FMAs, which needs more registers.
    const FUSED: bool = false;
    /// Whether a constant factor can absorb the sign of a turn.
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
            other.turned_mul_add::<INVERSE>(Self::Scalar::one(), self)
        } else {
            let x = other.turn::<INVERSE>();
            [self + x, self - x]
        }
    }
    /// `acc + x` and `acc - x`, where x is `self.turn() * factor`.
    #[inline(always)]
    fn turned_mul_add<const INVERSE: bool>(self, factor: Self::Scalar, acc: Self) -> [Self; 2] {
        let turned = self.turn::<INVERSE>();
        [turned.mul_add(factor, acc), turned.mul_add(-factor, acc)]
    }
}

/// Real and imaginary parts in separate registers.
#[derive(Clone, Copy)]
pub(crate) struct Split<T: FftScalar, B: Vector<T>> {
    pub(crate) re: B,
    pub(crate) im: B,
    scalar: PhantomData<T>,
}

impl<T: FftScalar, B: Vector<T>> Split<T, B> {
    #[inline(always)]
    pub(crate) fn new(re: B, im: B) -> Self {
        Self {
            re,
            im,
            scalar: PhantomData,
        }
    }

    /// Multiply by the root if INVERSE, or by its conjugate.
    #[inline(always)]
    pub(crate) fn rotated<const INVERSE: bool>(self, cos: B, sin: B) -> Self {
        let (re, im) = (self.re * cos, self.im * cos);
        if INVERSE {
            Self::new(self.im.neg_mul_add(sin, re), self.re.mul_add(sin, im))
        } else {
            Self::new(self.im.mul_add(sin, re), self.re.neg_mul_add(sin, im))
        }
    }
}

impl<T: FftScalar, B: Vector<T>> Add for Split<T, B> {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}
impl<T: FftScalar, B: Vector<T>> Sub for Split<T, B> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}
impl<T: FftScalar, B: Vector<T>> Mul for Split<T, B> {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.im.neg_mul_add(rhs.im, self.re * rhs.re),
            self.im.mul_add(rhs.re, self.re * rhs.im),
        )
    }
}

impl<T: FftScalar, B: Vector<T>> ComplexVector for Split<T, B> {
    type Scalar = T;
    const SPLIT: bool = true;
    const ONE_LANE: bool = B::LANES == 1;
    // No gain on x86, which has half as many registers.
    const FUSED: bool = crate::simd::ARM;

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
