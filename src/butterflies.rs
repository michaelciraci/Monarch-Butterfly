//! Short transforms shared by every engine, written once for any
//! [`ComplexVector`].
use crate::roots::scalar_twiddle;
use crate::scalar::Arithmetic;
use crate::simd::{ComplexVector, Interleaved, ScalarBackend, Split, Vector};
use crate::tuning::{FUSED_RADIX3, pairs_first};
use crate::{Complex, FftScalar};
use core::array::from_fn;
use core::marker::PhantomData;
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
        let bins = Butterfly::<_, N, INVERSE>::run::<N>(unrolled(
            #[inline(always)]
            |i| Split::new(ScalarBackend(input[i].re), ScalarBackend(input[i].im)),
        ));
        for (out, bin) in output.iter_mut().zip(bins) {
            *out = Complex::new(bin.re.0, bin.im.0);
        }
    } else {
        let bins = Butterfly::<_, N, INVERSE>::run::<N>(unrolled(
            #[inline(always)]
            |i| Interleaved::<T>::new(T::Simd::splat_sample(&input[i])),
        ));
        for (out, bin) in output.iter_mut().zip(bins) {
            *out = bin.0.first_sample();
        }
    }
}

/// Twiddles come from the table of order ROOTS.
pub(crate) struct Butterfly<V, const ROOTS: usize, const INVERSE: bool>(PhantomData<V>);

impl<V: ComplexVector, const ROOTS: usize, const INVERSE: bool> Butterfly<V, ROOTS, INVERSE> {
    /// R must divide ROOTS.
    #[inline(always)]
    pub(crate) fn run<const R: usize>(x: [V; R]) -> [V; R] {
        // Literal lengths, because passing R tripled the build time.
        match R {
            2 => same_len([x[0] + x[1], x[0] - x[1]]),
            3 => same_len(Self::three(same_len(x))),
            4 => same_len(Self::four(same_len(x))),
            5 => same_len(Self::odd::<5, { 5 / 2 }>(same_len(x))),
            6 if const { pairs_first::<V::Scalar>() } => {
                same_len(Self::coprime::<6, 2, 3>(same_len(x)))
            }
            6 => same_len(Self::coprime::<6, 3, 2>(same_len(x))),
            7 => same_len(Self::odd::<7, { 7 / 2 }>(same_len(x))),
            8 if V::FUSED => same_len(Self::fused_eight(same_len(x))),
            8 => same_len(Self::cooley_tukey::<8, 4, 2>(same_len(x))),
            9 => same_len(Self::cooley_tukey::<9, 3, 3>(same_len(x))),
            10 if const { pairs_first::<V::Scalar>() } => {
                same_len(Self::coprime::<10, 2, 5>(same_len(x)))
            }
            10 => same_len(Self::coprime::<10, 5, 2>(same_len(x))),
            11 => same_len(Self::odd::<11, { 11 / 2 }>(same_len(x))),
            12 => same_len(Self::coprime::<12, 4, 3>(same_len(x))),
            13 => same_len(Self::odd::<13, { 13 / 2 }>(same_len(x))),
            14 => same_len(Self::coprime::<14, 2, 7>(same_len(x))),
            15 => same_len(Self::coprime::<15, 3, 5>(same_len(x))),
            // Both rows use `fused_eight`.
            16 if V::FUSED => same_len(Self::cooley_tukey::<16, 2, 8>(same_len(x))),
            16 => same_len(Self::cooley_tukey::<16, 4, 4>(same_len(x))),
            17 => same_len(Self::odd::<17, { 17 / 2 }>(same_len(x))),
            18 => same_len(Self::coprime::<18, 2, 9>(same_len(x))),
            19 => same_len(Self::odd::<19, { 19 / 2 }>(same_len(x))),
            20 => same_len(Self::coprime::<20, 4, 5>(same_len(x))),
            21 => same_len(Self::coprime::<21, 3, 7>(same_len(x))),
            23 => same_len(Self::odd::<23, { 23 / 2 }>(same_len(x))),
            24 => same_len(Self::coprime::<24, 3, 8>(same_len(x))),
            25 => same_len(Self::cooley_tukey::<25, 5, 5>(same_len(x))),
            28 => same_len(Self::coprime::<28, 4, 7>(same_len(x))),
            29 => same_len(Self::odd::<29, { 29 / 2 }>(same_len(x))),
            31 => same_len(Self::odd::<31, { 31 / 2 }>(same_len(x))),
            _ => panic!("no butterfly of this length"),
        }
    }

    /// Good-Thomas. Some lengths take twice as long if any closure is not inlined.
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn coprime<const R: usize, const A: usize, const B: usize>(x: [V; R]) -> [V; R] {
        const {
            assert!(R == A * B);
            assert!(gcd(A, B) == 1);
        }
        let rows: [_; B] = unrolled(
            #[inline(always)]
            |b| {
                Self::run::<A>(unrolled(
                    #[inline(always)]
                    |a| x[(B * a + A * b) % R],
                ))
            },
        );
        let bins: [_; A] = unrolled(
            #[inline(always)]
            |a| {
                Self::run::<B>(from_fn(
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

    #[inline(always)]
    fn three([a, b, c]: [V; 3]) -> [V; 3] {
        let sum = b + c;
        let diff = b - c;
        let dc = a + sum;
        // The table's cosine is not exact.
        let root = Complex::new(-V::Scalar::HALF, V::Scalar::SQRT3_OVER_2);
        let even = sum.mul_add(root.re, a);
        let [x, y] = if FUSED_RADIX3 {
            diff.turned_mul_add::<INVERSE>(root.im, even)
        } else {
            let odd = Self::turned_sum(&[diff], &[root]);
            [even + odd, even - odd]
        };
        [dc, x, y]
    }

    // `cooley_tukey` was 38% slower for 4-point f32 on SSE2.
    #[inline(always)]
    fn four([a, b, c, d]: [V; 4]) -> [V; 4] {
        let even = a + c;
        let odd = b + d;
        let diff = a - c;
        let [x, y] = diff.add_turned::<INVERSE>(b - d);
        [even + odd, x, even - odd, y]
    }

    // 4 x 2 with the rotations fused into the last additions.
    #[inline(always)]
    fn fused_eight([a, b, c, d, e, f, g, h]: [V; 8]) -> [V; 8] {
        let even = Self::four([a, c, e, g]);
        let [e, f, g, h] = Self::four([b, d, f, h]);
        let [a, b, c, d] = even;
        let [c, g] = c.add_turned::<INVERSE>(g);
        // Still missing a factor of 1/sqrt(2).
        let [f, _] = f.add_turned::<INVERSE>(f);
        let [_, h] = h.add_turned::<INVERSE>(h);
        let s = V::Scalar::FRAC_1_SQRT_2();
        let (b, f) = (f.mul_add(s, b), f.mul_add(-s, b));
        let (d, h) = (h.mul_add(-s, d), h.mul_add(s, d));
        [a + e, b, c, d, a - e, f, g, h]
    }

    // Multiply by a root of order R, cheaply for eighth turns.
    #[inline(always)]
    fn rotate<const R: usize>(x: V, power: usize) -> V {
        if power == 0 {
            x
        } else if 4 * power == R {
            x.turn::<INVERSE>()
        } else if 8 * power == R {
            (x + x.turn::<INVERSE>()).scaled(V::Scalar::FRAC_1_SQRT_2())
        } else if 8 * power == 3 * R {
            (x.turn::<INVERSE>() - x).scaled(V::Scalar::FRAC_1_SQRT_2())
        } else {
            x.mul_root(scalar_twiddle::<ROOTS, INVERSE, V::Scalar>(
                power * (ROOTS / R),
            ))
        }
    }

    // B columns of A samples, then A rows of B.
    #[inline(always)]
    fn cooley_tukey<const R: usize, const A: usize, const B: usize>(x: [V; R]) -> [V; R] {
        const { assert!(R == A * B) }
        let columns: [_; B] = unrolled(
            #[inline(always)]
            |j| {
                let samples = unrolled(|i| x[i * B + j]);
                Self::run::<A>(samples)
            },
        );

        let rows: [_; A] = unrolled(
            #[inline(always)]
            |k| {
                let row = unrolled(|j| Self::rotate::<R>(columns[j][k], j * k));
                Self::run::<B>(row)
            },
        );

        unrolled(|k| rows[k % A][k / A])
    }

    // Bins k and R - k share their sums and differ in one sign.
    #[inline(always)]
    fn odd<const R: usize, const PAIRS: usize>(x: [V; R]) -> [V; R] {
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
        let mut dc = x0;
        for &sum in &sums {
            dc = dc + sum;
        }
        let bins: [_; PAIRS] = unrolled(
            #[inline(always)]
            |i| {
                let stride = (i + 1) * (ROOTS / R);
                let roots: [_; PAIRS] =
                    unrolled(|j| scalar_twiddle::<ROOTS, true, V::Scalar>((j + 1) * stride));

                let mut even = x0;
                for j in 0..PAIRS {
                    even = sums[j].mul_add(roots[j].re, even);
                }
                let odd = Self::turned_sum(&diffs, &roots);
                [even + odd, even - odd]
            },
        );
        unrolled(|k| match k {
            0 => dc,
            k if k <= PAIRS => bins[k - 1][0],
            _ => bins[R - 1 - k][1],
        })
    }

    /// `turn` of the sum of `values[j] * roots[j].im`.
    #[inline(always)]
    fn turned_sum<const K: usize>(values: &[V; K], roots: &[Complex<V::Scalar>; K]) -> V {
        if V::SIGNED {
            let mut sum = values[0].turned_scaled::<INVERSE>(roots[0].im);
            for j in 1..K {
                sum = values[j].turned_add::<INVERSE>(roots[j].im, sum);
            }
            sum
        } else {
            let mut sum = values[0].scaled(roots[0].im);
            for j in 1..K {
                sum = values[j].mul_add(roots[j].im, sum);
            }
            sum.turn::<INVERSE>()
        }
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

const fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_listed_length_has_a_butterfly() {
        fn check<const N: usize>() {
            let input: [f64; N] = from_fn(|i| (i * i % 7) as f64);
            let at = |i: usize| Split::new(ScalarBackend(input[i]), ScalarBackend(0.0));
            let bins = Butterfly::<_, N, false>::run::<N>(from_fn(at));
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
    fn rectangular_butterfly_matches_fused_eight() {
        let x = from_fn(|i| Split::new(ScalarBackend(i as f64), ScalarBackend((i * i) as f64)));
        let expected = Butterfly::<_, 24, true>::fused_eight(x);
        let actual = Butterfly::<_, 24, true>::cooley_tukey::<8, 4, 2>(x);
        for (a, b) in actual.into_iter().zip(expected) {
            assert!((a.re.0 - b.re.0).abs() < 1e-12);
            assert!((a.im.0 - b.im.0).abs() < 1e-12);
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
