//! Experimental row arithmetic. Keep the four complex lanes visible to LLVM
//! without architecture-specific types, pointer casts or explicit SIMD.
use super::{mixed::unrolled, Complex, FftScalar, Row};

impl<T: FftScalar> Row<T> {
    #[inline(always)]
    pub(super) fn add(self, rhs: Self) -> Self {
        Self(unrolled(|i| self.0[i] + rhs.0[i]))
    }

    #[inline(always)]
    pub(super) fn sub(self, rhs: Self) -> Self {
        Self(unrolled(|i| self.0[i] - rhs.0[i]))
    }

    #[inline(always)]
    pub(super) fn turn<const INVERSE: bool>(self) -> Self {
        Self(unrolled(|i| {
            let x = self.0[i];
            if INVERSE {
                Complex::new(-x.im, x.re)
            } else {
                Complex::new(x.im, -x.re)
            }
        }))
    }

    #[inline(always)]
    pub(super) fn transpose(rows: [[Complex<T>; 4]; 4]) -> [Self; 4] {
        unrolled(|i| Self(unrolled(|j| rows[j][i])))
    }

    #[inline(always)]
    pub(super) fn scaled(self, factor: T) -> Self {
        Self(unrolled(|i| self.0[i] * factor))
    }

    #[inline(always)]
    pub(super) fn mul_add(self, factor: T, acc: Self) -> Self {
        Self(unrolled(|i| {
            let (x, y) = (self.0[i], acc.0[i]);
            Complex::new(x.re.mul_add(factor, y.re), x.im.mul_add(factor, y.im))
        }))
    }

    #[inline(always)]
    pub(super) fn mul_roots(self, roots: [Complex<T>; 4]) -> Self {
        Self(unrolled(|i| {
            let (x, w) = (self.0[i], roots[i]);
            Complex::new(
                x.re.mul_add(w.re, x.im * -w.im),
                x.im.mul_add(w.re, x.re * w.im),
            )
        }))
    }
}
