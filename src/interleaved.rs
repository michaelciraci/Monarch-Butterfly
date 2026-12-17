//! Two passes down the columns of a matrix, with one transpose in between.
//! Each row holds four interleaved complex numbers, one AVX register for
//! f32 or two for f64. The same layout works with smaller vector widths.
use super::{scalar_twiddle, Complex, FftRoots, FftScalar, SimdBackend};
use core::array::from_fn;

mod mixed;

pub(super) const fn supports(n: usize) -> bool {
    matches!(n, 8 | 16 | 32 | 64 | 128) || mixed::supports(n)
}

#[inline(always)]
pub(super) fn apply<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    if const { mixed::single::preferred(N, T::Simd::LANES) } {
        return mixed::single::apply::<T, N, INVERSE>(input, output);
    }
    *output = match N {
        16 | 64 => square::<_, N, INVERSE>(input),
        32 | 128 => rectangle::<_, N, INVERSE>(input),
        8 => two_by_four::<_, N, INVERSE>(input),
        _ if const { mixed::supports(N) } => mixed::apply::<_, N, INVERSE>(input),
        _ => unreachable!("unsupported interleaved length"),
    };
}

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
        self.mul_roots(roots)
    }

    #[inline(always)]
    fn mul_roots(self, roots: [Complex<T>; 4]) -> Self {
        let re = Self(roots.map(|w| Complex::new(w.re, w.re)));
        let im = Self(roots.map(|w| Complex::new(-w.im, w.im)));
        let swapped = Self(self.0.map(|x| Complex::new(x.im, x.re)));
        Self::combine([self, re, swapped, im], |[a, r, b, i]| {
            T::Simd::mul_add(a, r, T::Simd::mul(b, i))
        })
    }
}

// The two four-point transforms fit side by side. Pair each even bin
// with its odd neighbor so the last add/sub produces contiguous outputs.
#[inline(always)]
fn two_by_four<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    let a = Row(from_fn(|i| input[i]));
    let b = Row(from_fn(|i| input[i + 4]));
    let even = a.add(b).0;
    let odd = a.sub(b).twiddle::<N, INVERSE>(1, 0).0;
    let pair = |i: usize| Row([even[i], odd[i], even[i + 1], odd[i + 1]]);
    let (x, y) = (pair(0), pair(2));
    let [a, b, c, d] = x.add(y).0;
    let diff = x.sub(y);
    let [e, f, _, _] = diff.0;
    let [_, _, g, h] = diff.turn::<INVERSE>().0;
    let lo = Row([a, b, e, f]);
    let hi = Row([c, d, g, h]);
    *[lo.add(hi).0, lo.sub(hi).0]
        .as_flattened()
        .first_chunk::<N>()
        .unwrap()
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
    let at = |i: usize| Row(from_fn(|j| input[(N / 8) * i + start + j]));
    let [a, b, c, d, e, f, g, h] =
        eight::<_, INVERSE>([at(0), at(1), at(2), at(3), at(4), at(5), at(6), at(7)]);
    [
        tile::<_, N, INVERSE>([a, b, c, d], 0, start),
        tile::<_, N, INVERSE>([e, f, g, h], 4, start),
    ]
}

#[inline(always)]
fn square<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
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

// A 16-point column transform by decimation in frequency. The sums
// produce even bins and the rotated differences produce odd bins.
#[inline(always)]
fn sixteen<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    [a, b, c, d]: [[Row<T>; 4]; 4],
) -> [[Row<T>; 8]; 2] {
    let first = |i: usize| if i < 4 { a[i] } else { b[i - 4] };
    let last = |i: usize| if i < 4 { c[i] } else { d[i - 4] };
    let sum = |i| first(i).add(last(i));
    let diff = |i| {
        let x = first(i).sub(last(i));
        match i {
            0 => x,
            2 => x.add(x.turn::<INVERSE>()).scale(),
            4 => x.turn::<INVERSE>(),
            6 => x.turn::<INVERSE>().sub(x).scale(),
            _ => x.mul_roots([scalar_twiddle::<N, INVERSE, T>(i * (N / 16)); 4]),
        }
    };
    [
        eight::<_, INVERSE>([
            sum(0),
            sum(1),
            sum(2),
            sum(3),
            sum(4),
            sum(5),
            sum(6),
            sum(7),
        ]),
        eight::<_, INVERSE>([
            diff(0),
            diff(1),
            diff(2),
            diff(3),
            diff(4),
            diff(5),
            diff(6),
            diff(7),
        ]),
    ]
}

#[inline(always)]
fn rectangle<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    assert!(matches!(N, 32 | 128));
    let a = columns::<_, N, INVERSE>(input, 0);
    if N == 32 {
        let lo = four::<_, INVERSE>(a[0]);
        let hi = four::<_, INVERSE>(a[1]);
        let rows: [_; 4] = from_fn(|i| [lo[i].0, hi[i].0]);
        return *rows
            .as_flattened()
            .as_flattened()
            .first_chunk::<N>()
            .unwrap();
    }
    let b = columns::<_, N, INVERSE>(input, 4);
    let c = columns::<_, N, INVERSE>(input, 8);
    let d = columns::<_, N, INVERSE>(input, 12);
    let [lo_even, lo_odd] = sixteen::<_, N, INVERSE>([a[0], b[0], c[0], d[0]]);
    let [hi_even, hi_odd] = sixteen::<_, N, INVERSE>([a[1], b[1], c[1], d[1]]);
    let pairs: [_; 8] = from_fn(|i| [lo_even[i].0, hi_even[i].0, lo_odd[i].0, hi_odd[i].0]);
    *pairs
        .as_flattened()
        .as_flattened()
        .first_chunk::<N>()
        .unwrap()
}

#[cfg(test)]
#[test]
fn public_dispatch() {
    use super::{Algorithm, FftPlan};
    fn check<T: FftScalar, const N: usize, const INVERSE: bool>() {
        let plan = FftPlan::<N, INVERSE>::algorithm::<T>();
        let correct = if T::Simd::PREFER_SPLIT.contains(&N) {
            matches!(plan, Algorithm::Composite)
        } else {
            matches!(plan, Algorithm::Interleaved) == (T::Simd::LANES > 1)
        };
        assert!(
            correct,
            "unexpected plan for size {N}, {}, inverse={INVERSE}",
            core::any::type_name::<T>()
        );
    }
    fn check_size<const N: usize>() {
        check::<f32, N, false>();
        check::<f32, N, true>();
        check::<f64, N, false>();
        check::<f64, N, true>();
    }
    check_size::<8>();
    check_size::<16>();
    check_size::<32>();
    check_size::<64>();
    check_size::<128>();

    // Multiple orientations can be legal. Pin the measured order as well
    // as the public dispatch so a priority change cannot silently flip it.
    macro_rules! check_pairs {
        ($height:literal; $($width:literal),*) => {$(
            assert_eq!(mixed::radix($height * $width), Some($height));
            check_size::<{ $height * $width }>();
        )*};
    }
    check_pairs!(2; 5, 7, 11, 13, 17, 19, 23, 29, 31);
    check_pairs!(3; 4, 5, 6, 7, 9, 11, 13, 15, 17, 19, 23, 29, 31);
    check_pairs!(4; 17, 19, 23, 29, 31);
    check_pairs!(5; 4, 5, 6, 11, 13, 15, 17, 19, 20, 23, 29, 31);
    check_pairs!(6; 4, 6, 9, 11, 13, 17, 19, 23, 29, 31);
    check_pairs!(7; 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 23, 24, 28);
    check_pairs!(9; 9, 13, 15, 17, 18, 19, 21);
    check_pairs!(10; 4, 5, 6, 8, 9, 11, 12, 13, 15, 16, 17, 19, 20);
    check_pairs!(11; 4, 8, 9, 11, 12, 13, 14, 15, 16, 17, 18);
    check_pairs!(12; 4, 6, 8, 9, 12, 13, 15, 16);
    check_pairs!(13; 4, 8, 13, 14, 15);
    assert!(matches!(
        FftPlan::<6, false>::algorithm::<f32>(),
        Algorithm::Radix3PowerOfTwo
    ));
    assert!(!matches!(
        FftPlan::<17, true>::algorithm::<f64>(),
        Algorithm::Interleaved
    ));
}
