//! Four samples, in registers of any width.
use crate::roots::scalar_twiddle;
use crate::simd::ComplexVector;
use crate::{Complex, FftScalar, Vector};
use core::array::from_fn;
use core::ops::{Add, Sub};

#[derive(Clone, Copy)]
pub(super) struct Row<T>(pub(super) [Complex<T>; 4]);

impl<T: FftScalar> Row<T> {
    #[inline(always)]
    pub(super) fn twiddle<const N: usize, const INVERSE: bool>(
        self,
        row: usize,
        start: usize,
    ) -> Self {
        if row == 0 {
            return self;
        }
        let roots: [_; 4] = from_fn(|i| scalar_twiddle::<N, INVERSE, T>(row * (start + i)));
        self.mul_roots(roots)
    }

    // Array arithmetic here was slower on NEON in the eight-point FFT.
    // Keep the register operations explicit, even for four samples.
    #[inline(always)]
    fn combine<const K: usize>(rows: [Self; K], op: impl Fn([T::Simd; K]) -> T::Simd) -> Self {
        let mut out = rows[0];
        let lanes = T::Simd::LANES;
        assert!(lanes > 0 && 8 % lanes == 0);
        let mut i = 0;
        while i < 8 {
            // SAFETY: Complex<T> is a repr(C) pair. Each of these arrays
            // contains eight scalars and the width divides eight exactly.
            unsafe {
                let inputs = from_fn(|j| T::Simd::load(rows[j].0.as_ptr().cast::<T>().add(i)));
                T::Simd::store(out.0.as_mut_ptr().cast::<T>().add(i), op(inputs));
            }
            i += lanes;
        }
        out
    }

    #[inline(always)]
    pub(super) fn mul_roots(self, roots: [Complex<T>; 4]) -> Self {
        self.mul_spread(&[
            roots.map(|w| Complex::new(w.re, w.re)),
            roots.map(|w| Complex::new(-w.im, w.im)),
        ])
    }

    /// Multiply by roots in the rows of `spread`.
    #[inline(always)]
    pub(super) fn mul_spread(self, roots: &[[Complex<T>; 4]; 2]) -> Self {
        let [re, im] = roots.map(Self);
        let swapped = Self(self.0.map(|x| Complex::new(x.im, x.re)));
        Self::combine([self, re, swapped, im], |[a, r, b, i]| {
            T::Simd::mul_add(a, r, b * i)
        })
    }
}

impl<T: FftScalar> Add for Row<T> {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self::combine([self, rhs], |[a, b]| a + b)
    }
}
impl<T: FftScalar> Sub for Row<T> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self::combine([self, rhs], |[a, b]| a - b)
    }
}

impl<T: FftScalar> ComplexVector for Row<T> {
    type Scalar = T;
    #[inline(always)]
    fn turn<const INVERSE: bool>(self) -> Self {
        if T::Simd::LANES == 1 {
            return Self(self.0.map(|x| {
                if INVERSE {
                    Complex::new(-x.im, x.re)
                } else {
                    Complex::new(x.im, -x.re)
                }
            }));
        }
        Self::combine([self], |[a]| a.swap_parts().negate_alternate::<INVERSE>())
    }
    #[inline(always)]
    fn scaled(self, factor: T) -> Self {
        Self::combine([self], |[a]| a * T::Simd::splat(factor))
    }
    #[inline(always)]
    fn mul_add(self, factor: T, acc: Self) -> Self {
        Self::combine([self, acc], |[x, y]| {
            T::Simd::mul_add(x, T::Simd::splat(factor), y)
        })
    }
    #[inline(always)]
    fn mul_root(self, root: Complex<T>) -> Self {
        self.mul_roots([root; 4])
    }
}
