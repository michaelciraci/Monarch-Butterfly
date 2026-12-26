//! Small butterflies shared by every engine. They are written once for any
//! [`ComplexVector`], so the caller decides what a lane holds.
//!
//! `catalogue` has one for every length in [`RADICES`]. `butterfly`
//! and `inlined_butterfly` run it, and differ only in how LLVM inlines it.
use crate::planner::FUSED_RADIX3;
use crate::roots::scalar_twiddle;
use crate::simd::ComplexVector;
use crate::{Complex, FftScalar};
use core::array::from_fn;
use num_traits::FloatConst;

/// The lengths that `catalogue` has a butterfly for.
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
pub(crate) fn four<V: ComplexVector, const INVERSE: bool>([a, b, c, d]: [V; 4]) -> [V; 4] {
    let even = a + c;
    let odd = b + d;
    let diff = a - c;
    let [x, y] = diff.add_turned::<INVERSE>(b - d);
    [even + odd, x, even - odd, y]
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
pub(crate) fn eight<V: ComplexVector, const INVERSE: bool>(
    [a, b, c, d, e, f, g, h]: [V; 8],
) -> [V; 8] {
    let even = four::<_, INVERSE>([a, c, e, g]);
    let [e, f, g, h] = four::<_, INVERSE>([b, d, f, h]);
    let [a, b, c, d] = even;
    let [c, g] = c.add_turned::<INVERSE>(g);
    let (b, f, d, h) = if V::FUSED {
        // The turns without their scale, which the sums below apply.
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

// A 16-point column transform by decimation in frequency. The sums
// produce even bins and the rotated differences produce odd bins.
#[inline(always)]
pub(crate) fn sixteen<V: ComplexVector, const N: usize, const INVERSE: bool>(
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
pub(crate) fn three<V: ComplexVector, const INVERSE: bool>(a: V, b: V, c: V) -> [V; 3] {
    let sum = b + c;
    let even = sum.mul_add(-V::Scalar::HALF, a);
    if FUSED_RADIX3 {
        // Two independent multiply-adds replace one scale and two dependent adds.
        let [x, y] = (b - c).turned_mul_add::<INVERSE>(V::Scalar::SQRT3_OVER_2, even);
        return [a + sum, x, y];
    }
    let odd = (b - c).turned_scaled::<INVERSE>(V::Scalar::SQRT3_OVER_2);
    [a + sum, even + odd, even - odd]
}

// Good-Thomas with n = 3a + 2b (mod 6) and k indexed by (k mod 2, k mod 3).
#[inline(always)]
pub(crate) fn six<V: ComplexVector, const INVERSE: bool>([a, b, c, d, e, f]: [V; 6]) -> [V; 6] {
    let even = three::<_, INVERSE>(a + d, c + f, e + b);
    let odd = three::<_, INVERSE>(a - d, c - f, e - b);
    [even[0], odd[1], even[2], odd[0], even[1], odd[2]]
}

// Three radix-3 transforms down the columns of a 3×3 matrix, followed by
// three across the rows. Each lane holds an independent 9-point transform.
#[inline(always)]
pub(crate) fn nine<V: ComplexVector, const N: usize, const INVERSE: bool>(
    [a, b, c, d, e, f, g, h, i]: [V; 9],
) -> [V; 9] {
    let u = three::<_, INVERSE>(a, d, g);
    let v = three::<_, INVERSE>(b, e, h);
    let w = three::<_, INVERSE>(c, f, i);
    let root = |k: usize| scalar_twiddle::<N, INVERSE, V::Scalar>(k * (N / 9));
    let x = three::<_, INVERSE>(u[0], v[0], w[0]);
    let y = three::<_, INVERSE>(u[1], v[1].mul_root(root(1)), w[1].mul_root(root(2)));
    let z = three::<_, INVERSE>(u[2], v[2].mul_root(root(2)), w[2].mul_root(root(4)));
    [x[0], y[0], z[0], x[1], y[1], z[1], x[2], y[2], z[2]]
}

// Use a 3×4 Good-Thomas permutation. Read from either the
// input matrix or the three transposed tiles of the 12×12 transform.
#[inline(always)]
pub(crate) fn twelve<V: ComplexVector, const INVERSE: bool>(at: impl Fn(usize) -> V) -> [V; 12] {
    let a = four::<_, INVERSE>([at(0), at(3), at(6), at(9)]);
    let b = four::<_, INVERSE>([at(4), at(7), at(10), at(1)]);
    let c = four::<_, INVERSE>([at(8), at(11), at(2), at(5)]);
    let column = |j: usize| three::<_, INVERSE>(a[j], b[j], c[j]);
    let [a, b, c, d] = [column(0), column(1), column(2), column(3)];
    [
        a[0], b[1], c[2], d[0], a[1], b[2], c[0], d[1], a[2], b[0], c[1], d[2],
    ]
}

#[inline(always)]
pub(crate) fn five<V: ComplexVector, const N: usize, const INVERSE: bool>(
    [a, b, c, d, e]: [V; 5],
) -> [V; 5] {
    let w1 = scalar_twiddle::<N, true, V::Scalar>(N / 5);
    let w2 = scalar_twiddle::<N, true, V::Scalar>(2 * (N / 5));
    let (s1, s2) = (b + e, c + d);
    let (d1, d2) = (b - e, c - d);
    // Bins k and 5-k share the cosine sum and have opposite sine terms.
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

// Two shared radix-5 passes. The first frequency is the low base-5
// digit of the final bin. Only the inner 4 by 4 block needs twiddles.
#[inline(always)]
pub(crate) fn twenty_five<V: ComplexVector, const N: usize, const INVERSE: bool>(
    at: impl Fn(usize) -> V,
) -> [V; 25] {
    let columns: [_; 5] = unrolled(
        #[inline(always)]
        |j| {
            five::<_, N, INVERSE>(unrolled(
                #[inline(always)]
                |i| at(5 * i + j),
            ))
        },
    );
    let rows: [_; 5] = unrolled(
        #[inline(always)]
        |k| {
            five::<_, N, INVERSE>(unrolled(
                #[inline(always)]
                |j| {
                    let x = columns[j][k];
                    if j * k == 0 {
                        x
                    } else {
                        x.mul_root(scalar_twiddle::<N, INVERSE, V::Scalar>(j * k * (N / 25)))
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

// Good-Thomas with n = 5a + 2b (mod 10). Bin k uses (k mod 2, k mod 5).
#[inline(always)]
pub(crate) fn ten<V: ComplexVector, const N: usize, const INVERSE: bool>(
    at: impl Fn(usize) -> V,
) -> [V; 10] {
    let [a, b, c, d, e] = [at(0), at(2), at(4), at(6), at(8)];
    let [f, g, h, i, j] = [at(5), at(7), at(9), at(1), at(3)];
    let even = five::<_, N, INVERSE>([a + f, b + g, c + h, d + i, e + j]);
    let odd = five::<_, N, INVERSE>([a - f, b - g, c - h, d - i, e - j]);
    [
        even[0], odd[1], even[2], odd[3], even[4], odd[0], even[1], odd[2], even[3], odd[4],
    ]
}

// Odd DFTs share sums and differences of opposite samples. The two
// outputs of each pair differ only by the sign of the rotated sine sum.
#[inline(always)]
pub(crate) fn odd<
    V: ComplexVector,
    const N: usize,
    const INVERSE: bool,
    const LEN: usize,
    const PAIRS: usize,
    F: Fn(usize) -> V,
>(
    at: F,
) -> [V; LEN] {
    const { assert!(LEN == 2 * PAIRS + 1) }
    let x0 = at(0);
    let sums: [_; PAIRS] = unrolled(
        #[inline(always)]
        |i| at(i + 1) + at(LEN - i - 1),
    );
    let diffs: [_; PAIRS] = unrolled(
        #[inline(always)]
        |i| at(i + 1) - at(LEN - i - 1),
    );
    let dc = sums.into_iter().fold(x0, |sum, x| sum + x);
    let bins: [_; PAIRS] = unrolled(
        #[inline(always)]
        |i| {
            let roots: [_; PAIRS] =
                unrolled(|j| scalar_twiddle::<N, true, V::Scalar>((j + 1) * (i + 1) * (N / LEN)));
            odd_pair::<_, INVERSE, PAIRS>(x0, &sums, &diffs, &roots)
        },
    );
    unrolled(|k| match k {
        0 => dc,
        k if k <= PAIRS => bins[k - 1][0],
        _ => bins[LEN - 1 - k][1],
    })
}

#[inline(always)]
pub(crate) fn odd_pair<V: ComplexVector, const INVERSE: bool, const PAIRS: usize>(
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

/// The sum of `values[j] * factors[j]`, multiplied by -i, or by i for the inverse.
#[inline(always)]
fn turned_sum<V: ComplexVector, const INVERSE: bool, const K: usize>(
    values: &[V; K],
    factors: [V::Scalar; K],
) -> V {
    if V::SIGNED {
        // Bins share the turned values, and the signs go into the factors.
        let mut sum = values[0].turned_scaled::<INVERSE>(factors[0]);
        for j in 1..K {
            sum = values[j].turned_add::<INVERSE>(factors[j], sum);
        }
        return sum;
    }
    let mut sum = values[0].scaled(factors[0]);
    for j in 1..K {
        sum = values[j].mul_add(factors[j], sum);
    }
    sum.turn::<INVERSE>()
}

/// Selects the butterfly of length LEN, a function that reads its inputs with
/// `at`. Roots come from the table of the whole transform, so LEN must divide N.
///
/// Call this in a const block. Then only the chosen function is compiled, and
/// LLVM sees a direct call. The arms are named functions, because LLVM does not
/// always inline closures here.
const fn catalogue<
    V: ComplexVector,
    const N: usize,
    const INVERSE: bool,
    const LEN: usize,
    const UNROLL: bool,
    F: Fn(usize) -> V,
>() -> fn(F) -> [V; LEN] {
    match LEN {
        2 | 3 | 4 | 5 | 6 | 8 | 9 | 10 | 12 | 16 | 25 => short::<V, N, INVERSE, LEN, UNROLL, F>,
        14 | 15 | 18 | 20 | 21 | 24 | 28 => coprime::<V, N, INVERSE, LEN, F>,
        7 => odd::<V, N, INVERSE, LEN, 3, F>,
        11 => odd::<V, N, INVERSE, LEN, 5, F>,
        13 => odd::<V, N, INVERSE, LEN, 6, F>,
        17 => odd::<V, N, INVERSE, LEN, 8, F>,
        19 => odd::<V, N, INVERSE, LEN, 9, F>,
        23 => odd::<V, N, INVERSE, LEN, 11, F>,
        29 => odd::<V, N, INVERSE, LEN, 14, F>,
        31 => odd::<V, N, INVERSE, LEN, 15, F>,
        _ => panic!("no butterfly of this length"),
    }
}

/// The lengths with a butterfly of their own. UNROLL reads the inputs with
/// `unrolled`, because LLVM can outline the library's `from_fn`.
#[inline(always)]
fn short<
    V: ComplexVector,
    const N: usize,
    const INVERSE: bool,
    const LEN: usize,
    const UNROLL: bool,
    F: Fn(usize) -> V,
>(
    at: F,
) -> [V; LEN] {
    match LEN {
        2 => {
            let (a, b) = (at(0), at(1));
            resize([a + b, a - b])
        }
        3 => resize(three::<_, INVERSE>(at(0), at(1), at(2))),
        4 => resize(four::<_, INVERSE>(unrolled(at))),
        5 => resize(five::<_, N, INVERSE>(collect::<_, _, UNROLL>(at))),
        6 => resize(six::<_, INVERSE>(collect::<_, _, UNROLL>(at))),
        8 => resize(eight::<_, INVERSE>(collect::<_, _, UNROLL>(at))),
        9 => resize(nine::<_, N, INVERSE>(collect::<_, _, UNROLL>(at))),
        10 => resize(ten::<_, N, INVERSE>(at)),
        12 => resize(twelve::<_, INVERSE>(at)),
        16 => {
            let rows = collect::<_, _, UNROLL>(
                #[inline(always)]
                |i| {
                    collect::<_, _, UNROLL>(
                        #[inline(always)]
                        |j| at(4 * i + j),
                    )
                },
            );
            let bins = sixteen::<_, N, INVERSE>(rows);
            resize(collect::<_, 16, UNROLL>(|k| bins[k % 2][k / 2]))
        }
        25 => resize(twenty_five::<_, N, INVERSE>(at)),
        _ => unreachable!(),
    }
}

// Both lengths are equal. The compiler cannot see that LEN is 5 in the arm for 5.
// `coprime` could avoid this copy, but that changed the code LLVM makes.
#[inline(always)]
fn resize<V: Copy, const FROM: usize, const TO: usize>(bins: [V; FROM]) -> [V; TO] {
    *bins.first_chunk().unwrap()
}

#[inline(always)]
fn collect<V: Copy, const K: usize, const UNROLL: bool>(at: impl Fn(usize) -> V) -> [V; K] {
    if UNROLL {
        unrolled(at)
    } else {
        from_fn(at)
    }
}

/// The butterfly of length LEN. LLVM decides whether to inline it.
#[inline(always)]
pub(crate) fn butterfly<
    V: ComplexVector,
    const N: usize,
    const INVERSE: bool,
    const LEN: usize,
    F: Fn(usize) -> V,
>(
    at: F,
) -> [V; LEN] {
    // A direct call gives LLVM other choices and changed many kernels.
    let run: fn(F) -> [V; LEN] = const {
        |at| {
            let run = const { catalogue::<V, N, INVERSE, LEN, false, F>() };
            run(at)
        }
    };
    run(at)
}

/// `butterfly` that is always inlined. LLVM outlines one that several lengths
/// share, and then returns every column through memory.
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
#[inline(always)]
pub(crate) fn inlined_butterfly<
    V: ComplexVector,
    const N: usize,
    const INVERSE: bool,
    const LEN: usize,
    F: Fn(usize) -> V,
>(
    at: F,
) -> [V; LEN] {
    let run = const { catalogue::<V, N, INVERSE, LEN, true, F>() };
    run(at)
}

// Good-Thomas transforms composed from two coprime butterflies.
// Both schedules read the same logical columns, either from transposed
// tiles or from the caller's output buffer.
// Mark every closure. LLVM outlines others, and lengths such as 196 then take twice
// as long. Bare function items leave their Fn shim out of line on ARM.
#[cfg_attr(not(debug_assertions), inline(always))]
pub(crate) fn coprime<
    V: ComplexVector,
    const N: usize,
    const INVERSE: bool,
    const WIDTH: usize,
    F: Fn(usize) -> V,
>(
    at: F,
) -> [V; WIDTH] {
    match WIDTH {
        14 => resize(compose::<_, 14, 2, 7>(
            at,
            #[inline(always)]
            |[a, b]| [a + b, a - b],
            #[inline(always)]
            |values| seven::<_, N, INVERSE>(values),
        )),
        21 => resize(compose::<_, 21, 3, 7>(
            at,
            #[inline(always)]
            |[a, b, c]| three::<_, INVERSE>(a, b, c),
            #[inline(always)]
            |values| seven::<_, N, INVERSE>(values),
        )),
        24 => resize(compose::<_, 24, 3, 8>(
            at,
            #[inline(always)]
            |[a, b, c]| three::<_, INVERSE>(a, b, c),
            #[inline(always)]
            |values| eight::<_, INVERSE>(values),
        )),
        28 => resize(compose::<_, 28, 4, 7>(
            at,
            #[inline(always)]
            |values| four::<_, INVERSE>(values),
            #[inline(always)]
            |values| seven::<_, N, INVERSE>(values),
        )),
        15 => resize(compose::<_, 15, 3, 5>(
            at,
            #[inline(always)]
            |[a, b, c]| three::<_, INVERSE>(a, b, c),
            #[inline(always)]
            |values| five::<_, N, INVERSE>(values),
        )),
        18 => resize(compose::<_, 18, 2, 9>(
            at,
            #[inline(always)]
            |[a, b]| [a + b, a - b],
            #[inline(always)]
            |values| nine::<_, N, INVERSE>(values),
        )),
        20 => resize(compose::<_, 20, 4, 5>(
            at,
            #[inline(always)]
            |values| four::<_, INVERSE>(values),
            #[inline(always)]
            |values| five::<_, N, INVERSE>(values),
        )),
        _ => unreachable!(),
    }
}

// Marked closures around this keep LLVM from outlining it. It then computes
// every lane, even for callers that only use the first.
#[inline(always)]
fn seven<V: ComplexVector, const N: usize, const INVERSE: bool>(values: [V; 7]) -> [V; 7] {
    odd::<_, N, INVERSE, 7, 3, _>(|i| values[i])
}

#[inline(always)]
fn compose<V: Copy, const WIDTH: usize, const A: usize, const B: usize>(
    at: impl Fn(usize) -> V,
    first: impl Fn([V; A]) -> [V; A],
    second: impl Fn([V; B]) -> [V; B],
) -> [V; WIDTH] {
    assert_eq!(WIDTH, A * B);
    const {
        // Only coprime factors visit every input and output exactly once.
        let (mut a, mut b) = (A, B);
        while b != 0 {
            (a, b) = (b, a % b);
        }
        assert!(a == 1);
    }
    // n = B*a + A*b (mod WIDTH). Each bin k uses (k mod A, k mod B).
    // Keep the input permutation inline with the first butterfly.
    let rows: [_; B] = unrolled(
        #[inline(always)]
        |b| {
            first(unrolled(
                #[inline(always)]
                |a| at((B * a + A * b) % WIDTH),
            ))
        },
    );
    let bins: [_; A] = unrolled(
        #[inline(always)]
        |a| {
            second(from_fn(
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

// Expose constant twiddle and tile indices to LLVM in optimized builds.
// Keep debug builds small and evaluate each element exactly once.
#[inline(always)]
pub(crate) fn unrolled<T: Copy, const K: usize>(mut f: impl FnMut(usize) -> T) -> [T; K] {
    const { assert!(K > 0 && K <= 31) }
    if cfg!(debug_assertions) {
        return from_fn(f);
    }
    let mut out = [f(0); K];
    macro_rules! fill {
        ($($i:literal),*) => { $(if K > $i { out[$i] = f($i); })* };
    }
    fill!(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19);
    fill!(20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30);
    out
}

// `RADICES` and the arms of `catalogue` are separate lists.
#[test]
fn every_listed_length_has_a_butterfly() {
    use crate::simd::{Pack, ScalarBackend};
    fn check<const N: usize>() {
        let input: [f64; N] = from_fn(|i| (i * i % 7) as f64);
        let at = |i: usize| Pack::new(ScalarBackend(input[i]), ScalarBackend(0.0));
        let bins = butterfly::<_, N, false, N, _>(at);
        for (k, bin) in bins.iter().enumerate() {
            let expected: Complex<f64> = (0..N)
                .map(|i| scalar_twiddle::<N, false, f64>(i * k) * input[i])
                .sum();
            assert!((Complex::new(bin.re.0, bin.im.0) - expected).norm() < 1e-11);
        }
    }
    // Selected in const evaluation, so that no other length is compiled.
    const CHECKS: [fn(); RADICES.len()] = {
        let mut checks: [fn(); RADICES.len()] = [|| (); RADICES.len()];
        let mut i = 0;
        while i < RADICES.len() {
            checks[i] = crate::with_const::with_const!(RADICES[i], N => check::<N>);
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
