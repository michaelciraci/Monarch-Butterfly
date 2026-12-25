//! Four interleaved complex numbers: one AVX register for f32 or two for f64.
//! The same layout works with smaller vector widths.
use crate::roots::scalar_twiddle;
use crate::simd::ComplexVector;
use crate::{Complex, FftRoots, FftScalar, SimdBackend};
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
    ) -> Self
    where
        T: FftRoots<N>,
    {
        if row == 0 {
            return self;
        }
        let roots: [_; 4] = from_fn(|i| scalar_twiddle::<N, INVERSE, T>(row * (start + i)));
        self.mul_roots(roots)
    }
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
    pub(super) fn transpose(rows: [[Complex<T>; 4]; 4]) -> [Self; 4] {
        if T::Simd::LANES != 8 {
            return from_fn(|i| Row(from_fn(|j| rows[j][i])));
        }
        // SAFETY: Each row of four repr(C) pairs fills one vector.
        let rows = rows.map(|row| unsafe { T::Simd::load(row.as_ptr().cast()) });
        T::Simd::transpose_samples(rows).map(|v| {
            let mut row = [Complex::new(T::zero(), T::zero()); 4];
            // SAFETY: As above.
            unsafe { T::Simd::store(row.as_mut_ptr().cast(), v) };
            Row(row)
        })
    }

    #[inline(always)]
    pub(super) fn mul_roots(self, roots: [Complex<T>; 4]) -> Self {
        let re = Self(roots.map(|w| Complex::new(w.re, w.re)));
        let im = Self(roots.map(|w| Complex::new(-w.im, w.im)));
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

// Rader's inner length is even but may end in a half row. Keep the
// spectral product on the same SIMD backend even with no_std math.
#[inline(always)]
pub(crate) fn multiply_spectrum<T: FftScalar, K: Copy>(
    spectrum: &mut [Complex<T>],
    kernel: &[Complex<K>],
    convert: impl Fn(K) -> T,
) {
    for (xs, ks) in spectrum.chunks_mut(4).zip(kernel.chunks(4)) {
        let values = Row(from_fn(|i| xs[i % xs.len()]));
        let roots = from_fn(|i| {
            let k = ks[i % ks.len()];
            Complex::new(convert(k.re), convert(k.im))
        });
        xs.copy_from_slice(&values.mul_roots(roots).0[..xs.len()]);
    }
}
