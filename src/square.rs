//! Two passes down the columns of a square, with one transpose in between.
//! Each row holds four interleaved complex numbers, one AVX register for
//! f32 or two for f64. The same layout works with smaller vector widths.
use super::{scalar_twiddle, Complex, FftRoots, FftScalar, SimdBackend};
use core::array::from_fn;

#[derive(Clone, Copy)]
struct Row<T>([Complex<T>; 4]);

type Vector<T> = <<T as FftScalar>::Simd as SimdBackend<T>>::Vector;

impl<T: FftScalar> Row<T> {
    #[inline(always)]
    fn combine<const K: usize>(rows: [Self; K], op: impl Fn([Vector<T>; K]) -> Vector<T>) -> Self {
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
    fn add(self, rhs: Self) -> Self {
        Self::combine([self, rhs], |[a, b]| T::Simd::add(a, b))
    }

    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self::combine([self, rhs], |[a, b]| T::Simd::sub(a, b))
    }

    #[inline(always)]
    fn turn<const INVERSE: bool>(self) -> Self {
        Self(T::Simd::rotate4::<INVERSE>(self.0))
    }

    #[inline(always)]
    fn scale(self) -> Self {
        let s = T::FRAC_1_SQRT_2();
        Self::combine([self], |[a]| T::Simd::mul(a, T::Simd::splat(s)))
    }

    #[inline(always)]
    fn twiddle<const N: usize, const INVERSE: bool>(self, row: usize, start: usize) -> Self
    where
        T: FftRoots<N>,
    {
        if row == 0 {
            return self;
        }
        let roots: [_; 4] = from_fn(|i| scalar_twiddle::<N, INVERSE, T>(row * (start + i)));
        let re = Self(roots.map(|w| Complex::new(w.re, w.re)));
        let im = Self(roots.map(|w| Complex::new(-w.im, w.im)));
        let swapped = Self(self.0.map(|x| Complex::new(x.im, x.re)));
        Self::combine([self, re, swapped, im], |[a, r, b, i]| {
            T::Simd::mul_add(a, r, T::Simd::mul(b, i))
        })
    }
}

#[inline(always)]
fn four<T: FftScalar, const INVERSE: bool>([a, b, c, d]: [Row<T>; 4]) -> [Row<T>; 4] {
    let even = a.add(c);
    let odd = b.add(d);
    let diff = a.sub(c);
    let rotated = b.sub(d).turn::<INVERSE>();
    [
        even.add(odd),
        diff.add(rotated),
        even.sub(odd),
        diff.sub(rotated),
    ]
}

#[inline(always)]
fn eight<T: FftScalar, const INVERSE: bool>([a, b, c, d, e, f, g, h]: [Row<T>; 8]) -> [Row<T>; 8] {
    let even = four::<_, INVERSE>([a, c, e, g]);
    let [e, f, g, h] = four::<_, INVERSE>([b, d, f, h]);
    let [a, b, c, d] = even;
    let f = f.add(f.turn::<INVERSE>()).scale();
    let g = g.turn::<INVERSE>();
    let h = h.turn::<INVERSE>().sub(h).scale();
    [
        a.add(e),
        b.add(f),
        c.add(g),
        d.add(h),
        a.sub(e),
        b.sub(f),
        c.sub(g),
        d.sub(h),
    ]
}

#[inline(always)]
fn tile<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    rows: [Row<T>; 4],
    base: usize,
    start: usize,
) -> [Row<T>; 4] {
    let at = |i: usize| rows[i].twiddle::<N, INVERSE>(base + i, start).0;
    T::Simd::transpose4([at(0), at(1), at(2), at(3)]).map(Row)
}

#[inline(always)]
fn columns<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    start: usize,
) -> [[Row<T>; 4]; 2] {
    // Spell out the eight loads so the optimizer sees fixed offsets
    // and keeps the first pass and both transposes in the same function.
    let at = |i: usize| Row(from_fn(|j| input[8 * i + start + j]));
    let [a, b, c, d, e, f, g, h] =
        eight::<_, INVERSE>([at(0), at(1), at(2), at(3), at(4), at(5), at(6), at(7)]);
    [
        tile::<_, N, INVERSE>([a, b, c, d], 0, start),
        tile::<_, N, INVERSE>([e, f, g, h], 4, start),
    ]
}

/// Direct benchmark entry for the interleaved 4×4 and 8×8 plans.
#[doc(hidden)]
#[inline(always)]
pub fn audit_square<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    let load = |i: usize| Row(from_fn(|j| input[i + j]));
    if N == 16 {
        let first = four::<_, INVERSE>(from_fn(|i| load(4 * i)));
        let mid = tile::<_, N, INVERSE>(first, 0, 0);
        let out = four::<_, INVERSE>(mid);
        return from_fn(|i| out[i / 4].0[i % 4]);
    }
    assert_eq!(N, 64);
    // Each group of four columns contributes one tile to each half of
    // the transposed matrix. The second pass writes natural frequency order.
    let left = columns::<_, N, INVERSE>(input, 0);
    let right = columns::<_, N, INVERSE>(input, 4);
    let finish = |i: usize| {
        let [a, b, c, d] = left[i];
        let [e, f, g, h] = right[i];
        eight::<_, INVERSE>([a, b, c, d, e, f, g, h])
    };
    let lo = finish(0);
    let hi = finish(1);
    let rows: [_; 8] = from_fn(|i| [lo[i].0, hi[i].0]);
    *rows
        .as_flattened()
        .as_flattened()
        .first_chunk::<N>()
        .unwrap()
}
