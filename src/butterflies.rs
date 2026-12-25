//! Small butterflies shared by every engine. They are written once for any
//! [`ComplexVector`], so the caller decides what a lane holds.
//!
//! `butterflies!` lists the lengths. `butterfly` selects one by its length.
use crate::planner::FUSED_RADIX3;
use crate::roots::scalar_twiddle;
use crate::simd::ComplexVector;
use crate::{Complex, FftRoots, FftScalar};
use core::array::from_fn;
use num_traits::FloatConst;

// One catalogue for both passes. Stable Rust needs literal array sizes at
// each call site, so expand it for planning and for kernel selection.
macro_rules! butterflies {
    ($visit:ident, $at:ident) => {
        $visit! {$at,
            2 => {
                let (a, b) = ($at(0), $at(1));
                [a + b, a - b]
            },
            3 => three::<_, INVERSE>($at(0), $at(1), $at(2)),
            4 => four::<_, INVERSE>(unrolled($at)),
            5 => five::<_, N, INVERSE>(from_fn($at)),
            6 => six::<_, INVERSE>(from_fn($at)),
            7 => odd::<_, N, INVERSE, 7, 3>($at),
            8 => eight::<_, INVERSE>(from_fn($at)),
            9 => nine::<_, N, INVERSE>(from_fn($at)),
            10 => ten::<_, N, INVERSE>($at),
            11 => odd::<_, N, INVERSE, 11, 5>($at),
            12 => twelve::<_, INVERSE>($at),
            13 => odd::<_, N, INVERSE, 13, 6>($at),
            14 => coprime::<_, N, INVERSE, 14>($at),
            15 => coprime::<_, N, INVERSE, 15>($at),
            16 => {
                let bins = sixteen::<_, N, INVERSE>(from_fn(|i| from_fn(|j| $at(4 * i + j))));
                let ordered: [_; 16] = from_fn(|k| bins[k % 2][k / 2]);
                ordered
            },
            17 => odd::<_, N, INVERSE, 17, 8>($at),
            18 => coprime::<_, N, INVERSE, 18>($at),
            19 => odd::<_, N, INVERSE, 19, 9>($at),
            20 => coprime::<_, N, INVERSE, 20>($at),
            21 => coprime::<_, N, INVERSE, 21>($at),
            23 => odd::<_, N, INVERSE, 23, 11>($at),
            24 => coprime::<_, N, INVERSE, 24>($at),
            25 => twenty_five::<_, N, INVERSE>($at),
            28 => coprime::<_, N, INVERSE, 28>($at),
            29 => odd::<_, N, INVERSE, 29, 14>($at),
            31 => odd::<_, N, INVERSE, 31, 15>($at),
        }
    };
}
pub(crate) use butterflies;

macro_rules! sizes {
    ($at:ident, $($size:literal => $bins:expr),+ $(,)?) => { &[$($size),+] };
}
pub(crate) const RADICES: &[usize] = butterflies!(sizes, at);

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
pub(crate) fn eight<V: ComplexVector, const INVERSE: bool>(
    [a, b, c, d, e, f, g, h]: [V; 8],
) -> [V; 8] {
    let even = four::<_, INVERSE>([a, c, e, g]);
    let [e, f, g, h] = four::<_, INVERSE>([b, d, f, h]);
    let [a, b, c, d] = even;
    let f = eighth_turn::<_, INVERSE>(f);
    let g = g.turn::<INVERSE>();
    let h = three_eighths_turn::<_, INVERSE>(h);
    [a + e, b + f, c + g, d + h, a - e, b - f, c - g, d - h]
}

// A 16-point column transform by decimation in frequency. The sums
// produce even bins and the rotated differences produce odd bins.
#[inline(always)]
pub(crate) fn sixteen<
    V: ComplexVector<Scalar: FftRoots<N>>,
    const N: usize,
    const INVERSE: bool,
>(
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
    let diff = (b - c).turn::<INVERSE>();
    if FUSED_RADIX3 {
        // Two independent multiply-adds replace one scale and two dependent adds.
        let scale = V::Scalar::SQRT3_OVER_2;
        return [
            a + sum,
            diff.mul_add(scale, even),
            diff.mul_add(-scale, even),
        ];
    }
    let odd = diff.scaled(V::Scalar::SQRT3_OVER_2);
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
pub(crate) fn nine<V: ComplexVector<Scalar: FftRoots<N>>, const N: usize, const INVERSE: bool>(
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
pub(crate) fn five<V: ComplexVector<Scalar: FftRoots<N>>, const N: usize, const INVERSE: bool>(
    [a, b, c, d, e]: [V; 5],
) -> [V; 5] {
    let w1 = scalar_twiddle::<N, true, V::Scalar>(N / 5);
    let w2 = scalar_twiddle::<N, true, V::Scalar>(2 * (N / 5));
    let (s1, s2) = (b + e, c + d);
    let (d1, d2) = (b - e, c - d);
    // Bins k and 5-k share the cosine sum and have opposite sine terms.
    let cosine = |p, q| s2.mul_add(q, s1.mul_add(p, a));
    let sine = |p, q| d2.mul_add(q, d1.scaled(p)).turn::<INVERSE>();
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
pub(crate) fn twenty_five<
    V: ComplexVector<Scalar: FftRoots<N>>,
    const N: usize,
    const INVERSE: bool,
>(
    at: impl Fn(usize) -> V,
) -> [V; 25] {
    let columns: [_; 5] = unrolled(|j| five::<_, N, INVERSE>(unrolled(|i| at(5 * i + j))));
    let rows: [_; 5] = unrolled(|k| {
        five::<_, N, INVERSE>(unrolled(|j| {
            let x = columns[j][k];
            if j * k == 0 {
                x
            } else {
                x.mul_root(scalar_twiddle::<N, INVERSE, V::Scalar>(j * k * (N / 25)))
            }
        }))
    });
    unrolled(|k| rows[k % 5][k / 5])
}

// Good-Thomas with n = 5a + 2b (mod 10). Bin k uses (k mod 2, k mod 5).
#[inline(always)]
pub(crate) fn ten<V: ComplexVector<Scalar: FftRoots<N>>, const N: usize, const INVERSE: bool>(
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
    V: ComplexVector<Scalar: FftRoots<N>>,
    const N: usize,
    const INVERSE: bool,
    const LEN: usize,
    const PAIRS: usize,
>(
    at: impl Fn(usize) -> V,
) -> [V; LEN] {
    const { assert!(LEN == 2 * PAIRS + 1) }
    let x0 = at(0);
    let sums: [_; PAIRS] = unrolled(|i| at(i + 1) + at(LEN - i - 1));
    let diffs: [_; PAIRS] = unrolled(|i| at(i + 1) - at(LEN - i - 1));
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
    let mut odd = diffs[0].scaled(roots[0].im);
    for j in 1..PAIRS {
        odd = diffs[j].mul_add(roots[j].im, odd);
    }
    let odd = odd.turn::<INVERSE>();
    [even + odd, even - odd]
}

// Resolve the concrete array type before monomorphization. The closure
// reads exactly LEN rows and LLVM can inline the selected butterfly.
#[inline(always)]
pub(crate) fn butterfly<
    V: ComplexVector<Scalar: FftRoots<N>>,
    const N: usize,
    const INVERSE: bool,
    const LEN: usize,
    F: Fn(usize) -> V,
>(
    read: F,
) -> [V; LEN] {
    macro_rules! select {
        ($at:ident, $($size:literal => $bins:expr),+ $(,)?) => {
            const {
                let kernel: fn(F) -> [V; LEN] = match LEN {
                    $($size => |$at: F| {
                        let bins: [V; $size] = $bins;
                        *bins.first_chunk::<LEN>().unwrap()
                    },)+
                    _ => unreachable!(),
                };
                kernel
            }
        };
    }
    let kernel = butterflies!(select, at);
    kernel(read)
}

/// `butterfly` that is always inlined. LLVM outlines a selected closure once
/// several lengths share it, and then returns every column through memory.
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
#[inline(always)]
pub(crate) fn inlined_butterfly<
    V: ComplexVector<Scalar: FftRoots<N>>,
    const N: usize,
    const INVERSE: bool,
    const LEN: usize,
    F: Fn(usize) -> V,
>(
    read: F,
) -> [V; LEN] {
    macro_rules! select {
        ($at:ident, $($size:literal => $bins:expr),+ $(,)?) => {
            const {
                let kernel: fn(F) -> [V; LEN] = match LEN {
                    $($size => {
                        #[inline(always)]
                        fn named<
                            V: ComplexVector<Scalar: FftRoots<N>>,
                            const N: usize,
                            const INVERSE: bool,
                            const LEN: usize,
                            F: Fn(usize) -> V,
                        >($at: F) -> [V; LEN] {
                            // The library version can be outlined as well.
                            #[allow(unused_imports)]
                            use unrolled as from_fn;
                            let bins: [V; $size] = $bins;
                            *bins.first_chunk::<LEN>().unwrap()
                        }
                        named::<V, N, INVERSE, LEN, F>
                    })+
                    _ => unreachable!(),
                };
                kernel
            }
        };
    }
    let kernel = butterflies!(select, at);
    kernel(read)
}

// Good-Thomas transforms composed from two coprime butterflies.
// Both schedules read the same logical columns, either from transposed
// tiles or from the caller's output buffer.
#[cfg_attr(not(debug_assertions), inline(always))]
pub(crate) fn coprime<
    V: ComplexVector<Scalar: FftRoots<N>>,
    const N: usize,
    const INVERSE: bool,
    const WIDTH: usize,
>(
    at: impl Fn(usize) -> V,
) -> [V; WIDTH] {
    let seven = |values: [V; 7]| odd::<_, N, INVERSE, 7, 3>(|i| values[i]);
    match WIDTH {
        14 => compose::<_, WIDTH, 2, 7>(at, |[a, b]| [a + b, a - b], seven),
        21 => compose::<_, WIDTH, 3, 7>(at, |[a, b, c]| three::<_, INVERSE>(a, b, c), seven),
        24 => compose::<_, WIDTH, 3, 8>(
            at,
            |[a, b, c]| three::<_, INVERSE>(a, b, c),
            eight::<_, INVERSE>,
        ),
        28 => compose::<_, WIDTH, 4, 7>(at, four::<_, INVERSE>, seven),
        15 => compose::<_, WIDTH, 3, 5>(
            at,
            |[a, b, c]| three::<_, INVERSE>(a, b, c),
            five::<_, N, INVERSE>,
        ),
        18 => compose::<_, WIDTH, 2, 9>(
            at,
            |[a, b]| [a + b, a - b],
            // A bare function item leaves the Fn shim out of line on ARM.
            #[inline(always)]
            |values| nine::<_, N, INVERSE>(values),
        ),
        20 => compose::<_, WIDTH, 4, 5>(at, four::<_, INVERSE>, five::<_, N, INVERSE>),
        _ => unreachable!(),
    }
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
        |b| first(unrolled(|a| at((B * a + A * b) % WIDTH))),
    );
    let bins: [_; A] = unrolled(
        #[inline(always)]
        |a| second(from_fn(|b| rows[b][a])),
    );
    unrolled(|k| bins[k % A][k % B])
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
