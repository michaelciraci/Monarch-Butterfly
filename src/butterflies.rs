//! Short transforms shared by every engine, written once for any
//! [`ComplexVector`].
use crate::roots::scalar_twiddle;
use crate::scalar::Arithmetic;
use crate::simd::{ComplexVector, Interleaved, ScalarBackend, Split, Vector};
use crate::tuning::FUSED_RADIX3;
use crate::{Complex, FftScalar};
use core::array::from_fn;
use num_traits::FloatConst;

pub(crate) const RADICES: &[usize] = &[
    2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 23, 24, 25, 28, 29, 31,
];

pub(crate) const fn has_butterfly(radix: usize) -> bool {
    let mut i = 0;
    while i < RADICES.len() {
        if RADICES[i] == radix {
            return true;
        }
        i += 1;
    }
    false
}

#[inline(always)]
pub(crate) fn transform<T: FftScalar, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    // Scalars are faster for the shortest lengths.
    if T::Simd::LANES == 1 || N == 2 || N == 4 && T::Simd::LANES == 8 {
        let bins = butterfly::<_, N, INVERSE, N>(unrolled(
            #[inline(always)]
            |i| Split::new(ScalarBackend(input[i].re), ScalarBackend(input[i].im)),
        ));
        for (out, bin) in output.iter_mut().zip(bins) {
            *out = Complex::new(bin.re.0, bin.im.0);
        }
    } else {
        let bins = butterfly::<_, N, INVERSE, N>(unrolled(
            #[inline(always)]
            |i| Interleaved::<T>::new(T::Simd::splat_sample(&input[i])),
        ));
        for (out, bin) in output.iter_mut().zip(bins) {
            *out = bin.0.first_sample();
        }
    }
}

/// ROOTS is the order of the table that the twiddles come from, a multiple of R.
#[inline(always)]
pub(crate) fn butterfly<
    V: ComplexVector,
    const ROOTS: usize,
    const INVERSE: bool,
    const R: usize,
>(
    x: [V; R],
) -> [V; R] {
    // Every arm has to compile for every R, so the lengths are literals.
    match R {
        2 => same_len(two(x[0], x[1])),
        3 => same_len(three::<_, INVERSE>(x[0], x[1], x[2])),
        4 => same_len(four::<_, INVERSE>(same_len(x))),
        5 => same_len(five::<_, ROOTS, INVERSE>(same_len(x))),
        6 => same_len(six::<_, INVERSE>(same_len(x))),
        7 => same_len(odd::<_, ROOTS, INVERSE, 7, { 7 / 2 }>(same_len(x))),
        8 => same_len(eight::<_, INVERSE>(same_len(x))),
        9 => same_len(nine::<_, ROOTS, INVERSE>(same_len(x))),
        10 => same_len(ten::<_, ROOTS, INVERSE>(same_len(x))),
        11 => same_len(odd::<_, ROOTS, INVERSE, 11, { 11 / 2 }>(same_len(x))),
        12 => same_len(twelve::<_, INVERSE>(same_len(x))),
        13 => same_len(odd::<_, ROOTS, INVERSE, 13, { 13 / 2 }>(same_len(x))),
        14 => same_len(coprime::<_, ROOTS, INVERSE, 14, 2, 7>(same_len(x))),
        15 => same_len(coprime::<_, ROOTS, INVERSE, 15, 3, 5>(same_len(x))),
        16 => same_len(sixteen::<_, ROOTS, INVERSE>(same_len(x))),
        17 => same_len(odd::<_, ROOTS, INVERSE, 17, { 17 / 2 }>(same_len(x))),
        18 => same_len(coprime::<_, ROOTS, INVERSE, 18, 2, 9>(same_len(x))),
        19 => same_len(odd::<_, ROOTS, INVERSE, 19, { 19 / 2 }>(same_len(x))),
        20 => same_len(coprime::<_, ROOTS, INVERSE, 20, 4, 5>(same_len(x))),
        21 => same_len(coprime::<_, ROOTS, INVERSE, 21, 3, 7>(same_len(x))),
        23 => same_len(odd::<_, ROOTS, INVERSE, 23, { 23 / 2 }>(same_len(x))),
        24 => same_len(coprime::<_, ROOTS, INVERSE, 24, 3, 8>(same_len(x))),
        25 => same_len(twenty_five::<_, ROOTS, INVERSE>(same_len(x))),
        28 => same_len(coprime::<_, ROOTS, INVERSE, 28, 4, 7>(same_len(x))),
        29 => same_len(odd::<_, ROOTS, INVERSE, 29, { 29 / 2 }>(same_len(x))),
        31 => same_len(odd::<_, ROOTS, INVERSE, 31, { 31 / 2 }>(same_len(x))),
        _ => panic!("no butterfly of this length"),
    }
}

/// Good-Thomas. Some lengths take twice as long if any closure is not inlined.
#[cfg_attr(not(debug_assertions), inline(always))]
fn coprime<
    V: ComplexVector,
    const ROOTS: usize,
    const INVERSE: bool,
    const R: usize,
    const A: usize,
    const B: usize,
>(
    x: [V; R],
) -> [V; R] {
    const {
        assert!(R == A * B);
        let (mut a, mut b) = (A, B);
        while b != 0 {
            (a, b) = (b, a % b);
        }
        assert!(a == 1);
    }
    let rows: [_; B] = unrolled(
        #[inline(always)]
        |b| {
            factor::<_, ROOTS, INVERSE, A>(unrolled(
                #[inline(always)]
                |a| x[(B * a + A * b) % R],
            ))
        },
    );
    let bins: [_; A] = unrolled(
        #[inline(always)]
        |a| {
            factor::<_, ROOTS, INVERSE, B>(from_fn(
                #[inline(always)]
                |b| rows[b][a],
            ))
        },
    );
    unrolled(
        #[inline(always)]
        |k| bins[k % A][k % B],
    )
}

// The factors of `coprime`. Calling `butterfly` would recurse without end at compile time.
#[inline(always)]
fn factor<V: ComplexVector, const ROOTS: usize, const INVERSE: bool, const R: usize>(
    x: [V; R],
) -> [V; R] {
    match R {
        2 => same_len(two(x[0], x[1])),
        3 => same_len(three::<_, INVERSE>(x[0], x[1], x[2])),
        4 => same_len(four::<_, INVERSE>(same_len(x))),
        5 => same_len(five::<_, ROOTS, INVERSE>(same_len(x))),
        7 => same_len(odd::<_, ROOTS, INVERSE, 7, { 7 / 2 }>(same_len(x))),
        8 => same_len(eight::<_, INVERSE>(same_len(x))),
        9 => same_len(nine::<_, ROOTS, INVERSE>(same_len(x))),
        _ => unreachable!(),
    }
}

#[inline(always)]
fn two<V: ComplexVector>(a: V, b: V) -> [V; 2] {
    [a + b, a - b]
}

#[inline(always)]
pub(crate) fn four<V: ComplexVector, const INVERSE: bool>([a, b, c, d]: [V; 4]) -> [V; 4] {
    let even = a + c;
    let odd = b + d;
    let diff = a - c;
    let [x, y] = diff.add_turned::<INVERSE>(b - d);
    [even + odd, x, even - odd, y]
}

// `turn` is a quarter.
#[inline(always)]
fn eighth_turn<V: ComplexVector, const INVERSE: bool>(x: V) -> V {
    (x + x.turn::<INVERSE>()).scaled(V::Scalar::FRAC_1_SQRT_2())
}
#[inline(always)]
fn three_eighths_turn<V: ComplexVector, const INVERSE: bool>(x: V) -> V {
    (x.turn::<INVERSE>() - x).scaled(V::Scalar::FRAC_1_SQRT_2())
}

#[inline(always)]
pub(crate) fn eight<V: ComplexVector, const INVERSE: bool>(
    [a, b, c, d, e, f, g, h]: [V; 8],
) -> [V; 8] {
    let even = four::<_, INVERSE>([a, c, e, g]);
    let [e, f, g, h] = four::<_, INVERSE>([b, d, f, h]);
    let [a, b, c, d] = even;
    let [c, g] = c.add_turned::<INVERSE>(g);
    let (b, f, d, h) = if V::FUSED {
        // The sums below apply the missing 1/sqrt(2).
        let [f, _] = f.add_turned::<INVERSE>(f);
        let [_, h] = h.add_turned::<INVERSE>(h);
        let s = V::Scalar::FRAC_1_SQRT_2();
        (
            f.mul_add(s, b),
            f.mul_add(-s, b),
            h.mul_add(-s, d),
            h.mul_add(s, d),
        )
    } else {
        let f = eighth_turn::<_, INVERSE>(f);
        let h = three_eighths_turn::<_, INVERSE>(h);
        (b + f, b - f, d + h, d - h)
    };
    [a + e, b, c, d, a - e, f, g, h]
}

// Decimation in frequency: sums give even bins, differences odd ones.
#[inline(always)]
fn sixteen<V: ComplexVector, const ROOTS: usize, const INVERSE: bool>(x: [V; 16]) -> [V; 16] {
    let sum = |i| x[i] + x[i + 8];
    let diff = |i| {
        let x = x[i] - x[i + 8];
        match i {
            0 => x,
            2 => eighth_turn::<_, INVERSE>(x),
            4 => x.turn::<INVERSE>(),
            6 => three_eighths_turn::<_, INVERSE>(x),
            _ => x.mul_root(scalar_twiddle::<ROOTS, INVERSE, V::Scalar>(
                i * (ROOTS / 16),
            )),
        }
    };
    let even = eight::<_, INVERSE>(unrolled(sum));
    let odd = eight::<_, INVERSE>(unrolled(diff));
    unrolled(|k| if k % 2 == 0 { even[k / 2] } else { odd[k / 2] })
}

#[inline(always)]
pub(crate) fn three<V: ComplexVector, const INVERSE: bool>(a: V, b: V, c: V) -> [V; 3] {
    let sum = b + c;
    let even = sum.mul_add(-V::Scalar::HALF, a);
    let [x, y] = if FUSED_RADIX3 {
        (b - c).turned_mul_add::<INVERSE>(V::Scalar::SQRT3_OVER_2, even)
    } else {
        let odd = (b - c).turned_scaled::<INVERSE>(V::Scalar::SQRT3_OVER_2);
        [even + odd, even - odd]
    };
    [a + sum, x, y]
}

// Good-Thomas, 2 x 3.
#[inline(always)]
pub(crate) fn six<V: ComplexVector, const INVERSE: bool>([a, b, c, d, e, f]: [V; 6]) -> [V; 6] {
    let even = three::<_, INVERSE>(a + d, c + f, e + b);
    let odd = three::<_, INVERSE>(a - d, c - f, e - b);
    [even[0], odd[1], even[2], odd[0], even[1], odd[2]]
}

#[inline(always)]
pub(crate) fn nine<V: ComplexVector, const ROOTS: usize, const INVERSE: bool>(
    [a, b, c, d, e, f, g, h, i]: [V; 9],
) -> [V; 9] {
    let u = three::<_, INVERSE>(a, d, g);
    let v = three::<_, INVERSE>(b, e, h);
    let w = three::<_, INVERSE>(c, f, i);
    let root = |k: usize| scalar_twiddle::<ROOTS, INVERSE, V::Scalar>(k * (ROOTS / 9));
    let x = three::<_, INVERSE>(u[0], v[0], w[0]);
    let y = three::<_, INVERSE>(u[1], v[1].mul_root(root(1)), w[1].mul_root(root(2)));
    let z = three::<_, INVERSE>(u[2], v[2].mul_root(root(2)), w[2].mul_root(root(4)));
    [x[0], y[0], z[0], x[1], y[1], z[1], x[2], y[2], z[2]]
}

// Good-Thomas, 3 x 4.
#[inline(always)]
pub(crate) fn twelve<V: ComplexVector, const INVERSE: bool>(x: [V; 12]) -> [V; 12] {
    let a = four::<_, INVERSE>([x[0], x[3], x[6], x[9]]);
    let b = four::<_, INVERSE>([x[4], x[7], x[10], x[1]]);
    let c = four::<_, INVERSE>([x[8], x[11], x[2], x[5]]);
    let column = |j: usize| three::<_, INVERSE>(a[j], b[j], c[j]);
    let [a, b, c, d] = [column(0), column(1), column(2), column(3)];
    [
        a[0], b[1], c[2], d[0], a[1], b[2], c[0], d[1], a[2], b[0], c[1], d[2],
    ]
}

#[inline(always)]
pub(crate) fn five<V: ComplexVector, const ROOTS: usize, const INVERSE: bool>(
    [a, b, c, d, e]: [V; 5],
) -> [V; 5] {
    let w1 = scalar_twiddle::<ROOTS, true, V::Scalar>(ROOTS / 5);
    let w2 = scalar_twiddle::<ROOTS, true, V::Scalar>(2 * (ROOTS / 5));
    let (s1, s2) = (b + e, c + d);
    let (d1, d2) = (b - e, c - d);
    let cosine = |p, q| s2.mul_add(q, s1.mul_add(p, a));
    let sine = |p, q| turned_sum::<_, INVERSE, 2>(&[d1, d2], [p, q]);
    let (c1, c2) = (cosine(w1.re, w2.re), cosine(w2.re, w1.re));
    let (s1_rot, s2_rot) = (sine(w1.im, w2.im), sine(w2.im, -w1.im));
    [
        (a + s1) + s2,
        c1 + s1_rot,
        c2 + s2_rot,
        c2 - s2_rot,
        c1 - s1_rot,
    ]
}

#[inline(always)]
pub(crate) fn twenty_five<V: ComplexVector, const ROOTS: usize, const INVERSE: bool>(
    x: [V; 25],
) -> [V; 25] {
    let columns: [_; 5] = unrolled(
        #[inline(always)]
        |j| {
            five::<_, ROOTS, INVERSE>(unrolled(
                #[inline(always)]
                |i| x[5 * i + j],
            ))
        },
    );
    let rows: [_; 5] = unrolled(
        #[inline(always)]
        |k| {
            five::<_, ROOTS, INVERSE>(unrolled(
                #[inline(always)]
                |j| {
                    let x = columns[j][k];
                    if j * k == 0 {
                        x
                    } else {
                        x.mul_root(scalar_twiddle::<ROOTS, INVERSE, V::Scalar>(
                            j * k * (ROOTS / 25),
                        ))
                    }
                },
            ))
        },
    );
    unrolled(
        #[inline(always)]
        |k| rows[k % 5][k / 5],
    )
}

// Good-Thomas, 2 x 5.
#[inline(always)]
pub(crate) fn ten<V: ComplexVector, const ROOTS: usize, const INVERSE: bool>(
    x: [V; 10],
) -> [V; 10] {
    let [a, b, c, d, e] = [x[0], x[2], x[4], x[6], x[8]];
    let [f, g, h, i, j] = [x[5], x[7], x[9], x[1], x[3]];
    let even = five::<_, ROOTS, INVERSE>([a + f, b + g, c + h, d + i, e + j]);
    let odd = five::<_, ROOTS, INVERSE>([a - f, b - g, c - h, d - i, e - j]);
    [
        even[0], odd[1], even[2], odd[3], even[4], odd[0], even[1], odd[2], even[3], odd[4],
    ]
}

// Bins k and R - k share their sums and differ in one sign.
#[inline(always)]
pub(crate) fn odd<
    V: ComplexVector,
    const ROOTS: usize,
    const INVERSE: bool,
    const R: usize,
    const PAIRS: usize,
>(
    x: [V; R],
) -> [V; R] {
    const { assert!(R == 2 * PAIRS + 1) }
    let x0 = x[0];
    let sums: [_; PAIRS] = unrolled(
        #[inline(always)]
        |i| x[i + 1] + x[R - i - 1],
    );
    let diffs: [_; PAIRS] = unrolled(
        #[inline(always)]
        |i| x[i + 1] - x[R - i - 1],
    );
    let dc = sums.into_iter().fold(x0, |sum, x| sum + x);
    let bins: [_; PAIRS] = unrolled(
        #[inline(always)]
        |i| {
            let roots: [_; PAIRS] = unrolled(|j| {
                scalar_twiddle::<ROOTS, true, V::Scalar>((j + 1) * (i + 1) * (ROOTS / R))
            });
            odd_pair::<_, INVERSE, PAIRS>(x0, &sums, &diffs, &roots)
        },
    );
    unrolled(|k| match k {
        0 => dc,
        k if k <= PAIRS => bins[k - 1][0],
        _ => bins[R - 1 - k][1],
    })
}

#[inline(always)]
fn odd_pair<V: ComplexVector, const INVERSE: bool, const PAIRS: usize>(
    x0: V,
    sums: &[V; PAIRS],
    diffs: &[V; PAIRS],
    roots: &[Complex<V::Scalar>; PAIRS],
) -> [V; 2] {
    let mut even = x0;
    for j in 0..PAIRS {
        even = sums[j].mul_add(roots[j].re, even);
    }
    let odd = turned_sum::<_, INVERSE, PAIRS>(
        diffs,
        from_fn(
            #[inline(always)]
            |j| roots[j].im,
        ),
    );
    [even + odd, even - odd]
}

/// `turn` of the sum of `values[j] * factors[j]`.
#[inline(always)]
fn turned_sum<V: ComplexVector, const INVERSE: bool, const K: usize>(
    values: &[V; K],
    factors: [V::Scalar; K],
) -> V {
    if V::SIGNED {
        let mut sum = values[0].turned_scaled::<INVERSE>(factors[0]);
        for j in 1..K {
            sum = values[j].turned_add::<INVERSE>(factors[j], sum);
        }
        sum
    } else {
        let mut sum = values[0].scaled(factors[0]);
        for j in 1..K {
            sum = values[j].mul_add(factors[j], sum);
        }
        sum.turn::<INVERSE>()
    }
}

#[inline(always)]
fn same_len<V: Copy, const FROM: usize, const TO: usize>(x: [V; FROM]) -> [V; TO] {
    assert!(FROM == TO);
    *x.first_chunk().unwrap()
}

// Unlike `from_fn`, LLVM always inlines this, and folds the twiddles of constant
// indices.
#[inline(always)]
pub(crate) fn unrolled<T: Copy, const K: usize>(mut f: impl FnMut(usize) -> T) -> [T; K] {
    const { assert!(matches!(K, 1..=31)) }
    if cfg!(debug_assertions) {
        return from_fn(f);
    }
    let mut out = [f(0); K];
    macro_rules! fill {
        ($($i:literal),*) => { $(if K > $i { out[$i] = f($i); })* };
    }
    fill!(
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19
    );
    fill!(20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_listed_length_has_a_butterfly() {
        fn check<const N: usize>() {
            let input: [f64; N] = from_fn(|i| (i * i % 7) as f64);
            let at = |i: usize| Split::new(ScalarBackend(input[i]), ScalarBackend(0.0));
            let bins = butterfly::<_, N, false, N>(from_fn(at));
            for (k, bin) in bins.iter().enumerate() {
                let expected: Complex<f64> = (0..N)
                    .map(|i| scalar_twiddle::<N, false, f64>(i * k) * input[i])
                    .sum();
                assert!((Complex::new(bin.re.0, bin.im.0) - expected).norm() < 1e-11);
            }
        }
        const CHECKS: [fn(); RADICES.len()] = {
            let mut checks: [fn(); RADICES.len()] = [|| (); RADICES.len()];
            let mut i = 0;
            while i < RADICES.len() {
                checks[i] = crate::with_const::with_const!(const N = RADICES[i]; check::<N>);
                i += 1;
            }
            checks
        };
        for check in CHECKS {
            check();
        }
    }

    #[test]
    fn unrolled_visits_each_index_once_in_order() {
        let mut next = 0;
        let values: [usize; 31] = unrolled(|i| {
            assert_eq!(i, next);
            next += 1;
            i
        });
        assert_eq!(values, from_fn(|i| i));
        assert_eq!(next, values.len());
        assert_eq!(unrolled(|i| i), [0]);
    }
}
