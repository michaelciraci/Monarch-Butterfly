//! Length 8, with both four-point transforms side by side. The general kernel took up
//! to 13% longer in f32.
use crate::roots::scalar_twiddle;
use crate::{Complex, FftScalar, Vector};
use core::array::from_fn;
use core::ops::{Add, Sub};

/// Four samples, in registers of any width.
#[derive(Clone, Copy)]
struct Row<T>([Complex<T>; 4]);

impl<T: FftScalar> Row<T> {
    // Array arithmetic here was slower on NEON. Keep the register operations
    // explicit, even for four samples.
    #[inline(always)]
    fn combine<const K: usize>(
        rows: [Self; K],
        op: impl Fn([T::Compact; K]) -> T::Compact,
    ) -> Self {
        let mut out = rows[0];
        let lanes = T::Compact::LANES;
        assert!(lanes > 0 && 8 % lanes == 0);
        let mut i = 0;
        while i < 8 {
            // SAFETY: Complex<T> is a repr(C) pair. Each of these arrays
            // contains eight scalars and the width divides eight exactly.
            unsafe {
                let inputs = from_fn(|j| T::Compact::load(rows[j].0.as_ptr().cast::<T>().add(i)));
                T::Compact::store(out.0.as_mut_ptr().cast::<T>().add(i), op(inputs));
            }
            i += lanes;
        }
        out
    }

    #[inline(always)]
    fn mul_roots(self, roots: [Complex<T>; 4]) -> Self {
        let re = Self(roots.map(|w| Complex::new(w.re, w.re)));
        let im = Self(roots.map(|w| Complex::new(-w.im, w.im)));
        let swapped = Self(self.0.map(|x| Complex::new(x.im, x.re)));
        Self::combine([self, re, swapped, im], |[a, r, b, i]| {
            T::Compact::mul_add(a, r, b * i)
        })
    }

    /// Multiply by -i, or by i for the inverse.
    #[inline(always)]
    fn turn<const INVERSE: bool>(self) -> Self {
        Self::combine([self], |[a]| a.swap_parts().negate_alternate::<INVERSE>())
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

#[inline(always)]
pub(super) fn transform<T: FftScalar, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    let a = Row(from_fn(|i| input[i]));
    let b = Row(from_fn(|i| input[i + 4]));
    let even = (a + b).0;
    let roots = from_fn(|i| scalar_twiddle::<N, INVERSE, T>(i));
    let odd = (a - b).mul_roots(roots).0;
    let pair = |i: usize| Row([even[i], odd[i], even[i + 1], odd[i + 1]]);
    let (x, y) = (pair(0), pair(2));
    let [a, b, c, d] = (x + y).0;
    let diff = x - y;
    let [e, f, _, _] = diff.0;
    let [_, _, g, h] = diff.turn::<INVERSE>().0;
    let lo = Row([a, b, e, f]);
    let hi = Row([c, d, g, h]);
    *[(lo + hi).0, (lo - hi).0]
        .as_flattened()
        .first_chunk::<N>()
        .unwrap()
}
