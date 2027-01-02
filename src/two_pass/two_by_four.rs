//! Length 8. Process both four-point FFTs together to fill every lane.
use super::grouped::twiddle;
use crate::simd::ComplexVector;
use crate::simd::interleaved::{Interleaved, load, store};
use crate::{Complex, FftScalar, Vector};

#[inline(always)]
pub(super) fn transform<T: FftScalar, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    const { assert!(N == 8) }
    let row = |x: &[Complex<T>]| Interleaved::new(load::<T, T::Compact, 4>(x));
    let a = row(input);
    let b = row(&input[4..]);
    let even = a + b;
    let odd = twiddle::<T, _, N, INVERSE, 4>(a - b, 1, 0);

    // Interleave even and odd bins.
    let x = select(even, odd, [0, 4, 1, 5]);
    let y = select(even, odd, [2, 6, 3, 7]);
    let sum = x + y;
    let diff = x - y;
    let lo = select(sum, diff, [0, 1, 4, 5]);
    let hi = select(sum, diff.turn::<INVERSE>(), [2, 3, 6, 7]);
    store::<T, _, 4>(lo + hi, output);
    store::<T, _, 4>(lo - hi, &mut output[4..]);
}

#[inline(always)]
fn select<T: FftScalar, V: Vector<T>>(
    a: Interleaved<T, V>,
    b: Interleaved<T, V>,
    samples: [usize; 4],
) -> Interleaved<T, V> {
    let lane_pairs = samples.map(|s| [2 * s, 2 * s + 1]);
    Interleaved::new(a.0.pick(b.0, |i| lane_pairs.as_flattened()[i]))
}
