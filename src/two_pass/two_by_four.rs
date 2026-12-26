//! Length 8 in rows of four samples.
use super::Row;
use crate::simd::ComplexVector;
use crate::{Complex, FftScalar};
use core::array::from_fn;

// The two four-point transforms fit side by side. Pair each even bin
// with its odd neighbor so the last add/sub produces contiguous outputs.
#[inline(always)]
pub(super) fn transform<T: FftScalar, const N: usize, const INVERSE: bool>(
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
