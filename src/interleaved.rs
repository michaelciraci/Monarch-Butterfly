//! Two passes down the columns of a matrix, with one transpose in between.
//! Each row holds four interleaved complex numbers, one AVX register for
//! f32 or two for f64. The same layout works with smaller vector widths.
use super::{scalar_twiddle, Complex, FftRoots, FftScalar, SimdBackend};
use crate::simd::ComplexVector;
use core::array::from_fn;
use core::ops::{Add, Sub};
use num_traits::FloatConst;

mod mixed;
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
pub(crate) use mixed::composite;
pub(crate) use mixed::{butterfly, fused, unrolled};
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
pub(crate) mod native;

// A single transform can reuse a row butterfly. Every lane is identical,
// so the optimizer can discard all but the first result.
#[inline(always)]
pub(super) fn direct<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let bins = mixed::butterfly::<_, N, INVERSE, N, _>(|i| Row([input[i]; 4]));
    *output = bins.map(|row| row.0[0]);
}

pub(super) const fn supports(n: usize) -> bool {
    matches!(n, 8 | 16 | 32 | 64 | 128) || mixed::supports(n)
}

#[inline(always)]
pub(super) fn apply<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const RADER_INNER: bool,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    if (N == 16 && T::try_tiles::<INVERSE, 4, 4>(input, output))
        || (N == 64 && T::try_tiles::<INVERSE, 8, 8>(input, output))
    {
        return;
    }
    *output = match N {
        16 | 64 => square::<_, N, INVERSE>(input),
        32 | 128 => rectangle::<_, N, INVERSE>(input),
        8 => two_by_four::<_, N, INVERSE>(input),
        _ if const { mixed::supports(N) } => {
            return mixed::apply::<_, N, INVERSE, RADER_INNER>(input, output)
        }
        _ => unreachable!("unsupported interleaved length"),
    };
}

#[derive(Clone, Copy)]
struct Row<T>([Complex<T>; 4]);

impl<T: FftScalar> Row<T> {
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
    fn transpose(rows: [[Complex<T>; 4]; 4]) -> [Self; 4] {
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
    fn mul_roots(self, roots: [Complex<T>; 4]) -> Self {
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
pub(super) fn multiply_spectrum<T: FftScalar, K: Copy>(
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

// The two four-point transforms fit side by side. Pair each even bin
// with its odd neighbor so the last add/sub produces contiguous outputs.
#[inline(always)]
fn two_by_four<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    let a = Row(from_fn(|i| input[i]));
    let b = Row(from_fn(|i| input[i + 4]));
    let even = (a + b).0;
    let odd = (a - b).twiddle::<N, INVERSE>(1, 0).0;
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

#[inline(always)]
pub(crate) fn four<V: ComplexVector, const INVERSE: bool>([a, b, c, d]: [V; 4]) -> [V; 4] {
    let even = a + c;
    let odd = b + d;
    let diff = a - c;
    let rotated = (b - d).turn::<INVERSE>();
    [even + odd, diff + rotated, even - odd, diff - rotated]
}

/// Multiply by the eighth root of unity, where `turn` is a quarter.
#[inline(always)]
fn eighth_turn<V: ComplexVector, const INVERSE: bool>(x: V) -> V {
    (x + x.turn::<INVERSE>()).scaled(V::Scalar::FRAC_1_SQRT_2())
}
#[inline(always)]
fn three_eighths_turn<V: ComplexVector, const INVERSE: bool>(x: V) -> V {
    (x.turn::<INVERSE>() - x).scaled(V::Scalar::FRAC_1_SQRT_2())
}

#[inline(always)]
fn eight<V: ComplexVector, const INVERSE: bool>([a, b, c, d, e, f, g, h]: [V; 8]) -> [V; 8] {
    let even = four::<_, INVERSE>([a, c, e, g]);
    let [e, f, g, h] = four::<_, INVERSE>([b, d, f, h]);
    let [a, b, c, d] = even;
    let f = eighth_turn::<_, INVERSE>(f);
    let g = g.turn::<INVERSE>();
    let h = three_eighths_turn::<_, INVERSE>(h);
    [a + e, b + f, c + g, d + h, a - e, b - f, c - g, d - h]
}

#[inline(always)]
fn tile<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    rows: [Row<T>; 4],
    base: usize,
    start: usize,
) -> [Row<T>; 4] {
    let at = |i: usize| rows[i].twiddle::<N, INVERSE>(base + i, start).0;
    Row::transpose([at(0), at(1), at(2), at(3)])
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
fn sixteen<V: ComplexVector<Scalar: FftRoots<N>>, const N: usize, const INVERSE: bool>(
    [a, b, c, d]: [[V; 4]; 4],
) -> [[V; 8]; 2] {
    let first = |i: usize| if i < 4 { a[i] } else { b[i - 4] };
    let last = |i: usize| if i < 4 { c[i] } else { d[i - 4] };
    let sum = |i| first(i) + last(i);
    let diff = |i| {
        let x = first(i) - last(i);
        match i {
            0 => x,
            2 => eighth_turn::<_, INVERSE>(x),
            4 => x.turn::<INVERSE>(),
            6 => three_eighths_turn::<_, INVERSE>(x),
            _ => x.mul_root(scalar_twiddle::<N, INVERSE, V::Scalar>(i * (N / 16))),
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
    use crate::planner::{Algorithm, FftPlan};
    fn check<T: FftScalar, const N: usize, const INVERSE: bool>() {
        let plan = FftPlan::<N, INVERSE>::algorithm::<T>();
        assert_eq!(
            matches!(plan, Algorithm::Interleaved),
            T::Simd::LANES > 1,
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

    for n in 1..=crate::MAX_LEN {
        if let Some(height) = mixed::radix(n) {
            assert!(n.is_multiple_of(height) && n / height >= 4);
        }
    }
    check_size::<{ 8 * 17 }>();
    check_size::<{ 8 * 19 }>();
    check_size::<{ 8 * 23 }>();
    assert!(matches!(
        FftPlan::<6, false>::algorithm::<f32>(),
        Algorithm::Composite
    ));
    assert!(!matches!(
        FftPlan::<17, true>::algorithm::<f64>(),
        Algorithm::Interleaved
    ));
}
