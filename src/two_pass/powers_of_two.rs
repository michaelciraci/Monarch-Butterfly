//! Lengths 8, 16, 32, 64 and 128 in rows of four samples.
use super::Row;
use crate::butterflies::{eight, four, sixteen};
use crate::simd::ComplexVector;
use crate::{Complex, FftRoots};
use core::array::from_fn;

// The two four-point transforms fit side by side. Pair each even bin
// with its odd neighbor so the last add/sub produces contiguous outputs.
#[inline(always)]
pub(super) fn two_by_four<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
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
pub(super) fn square<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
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

#[inline(always)]
pub(super) fn rectangle<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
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
