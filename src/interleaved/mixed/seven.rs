//! Seven-row output permutations for widths 16 and 24.
use super::{columns, eight, from_fn, sixteen, three, Complex, FftRoots, FftScalar, Row};

// Good-Thomas with n = 3a + 8b (mod 24). Each output k uses (k mod 8, k mod 3).
#[inline(always)]
fn twenty_four<T: FftScalar, const INVERSE: bool>(tiles: [[Row<T>; 4]; 6]) -> [[Row<T>; 3]; 8] {
    let at = |i: usize| tiles[i / 4][i % 4];
    let a = eight::<_, INVERSE>(from_fn(|i| at(3 * i)));
    let b = eight::<_, INVERSE>(from_fn(|i| at((3 * i + 8) % 24)));
    let c = eight::<_, INVERSE>(from_fn(|i| at((3 * i + 16) % 24)));
    let column = |i: usize| three::<_, INVERSE>(a[i], b[i], c[i]);
    [
        column(0),
        column(1),
        column(2),
        column(3),
        column(4),
        column(5),
        column(6),
        column(7),
    ]
}

#[inline(always)]
fn pack<T>(Row([a, b, c, d]): Row<T>, Row([e, f, g, _]): Row<T>) -> [Complex<T>; 7] {
    [a, b, c, d, e, f, g]
}

#[inline(always)]
pub(super) fn collect<T: Copy, const N: usize, const WIDTH: usize>(
    lo: [Row<T>; WIDTH],
    hi: [Row<T>; WIDTH],
) -> [Complex<T>; N] {
    let rows: [_; WIDTH] = super::pack_rows(|i| pack(lo[i], hi[i]));
    *rows.as_flattened().first_chunk::<N>().unwrap()
}

#[cfg_attr(not(debug_assertions), inline(always))]
pub(super) fn apply<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    let [lo0, hi0, _] = columns::<_, N, INVERSE>(input, N / 7, 0);
    let [lo1, hi1, _] = columns::<_, N, INVERSE>(input, N / 7, 4);
    let [lo2, hi2, _] = columns::<_, N, INVERSE>(input, N / 7, 8);
    let [lo3, hi3, _] = columns::<_, N, INVERSE>(input, N / 7, 12);
    if N == 7 * 16 {
        // sixteen returns even and odd bins separately.
        let [lo_even, lo_odd] = sixteen::<_, N, INVERSE>([lo0, lo1, lo2, lo3]);
        let [hi_even, hi_odd] = sixteen::<_, N, INVERSE>([hi0, hi1, hi2, hi3]);
        let pairs: [_; 8] = from_fn(|i| [pack(lo_even[i], hi_even[i]), pack(lo_odd[i], hi_odd[i])]);
        return *pairs
            .as_flattened()
            .as_flattened()
            .first_chunk::<N>()
            .unwrap();
    }
    assert_eq!(N, 7 * 24);
    let [lo4, hi4, _] = columns::<_, N, INVERSE>(input, N / 7, 16);
    let [lo5, hi5, _] = columns::<_, N, INVERSE>(input, N / 7, 20);
    let lo = twenty_four::<_, INVERSE>([lo0, lo1, lo2, lo3, lo4, lo5]);
    let hi = twenty_four::<_, INVERSE>([hi0, hi1, hi2, hi3, hi4, hi5]);
    // Fuse the Good-Thomas permutation with dropping the padding lane.
    // Fixed offsets avoid a separate packing loop and copy at 168 f64.
    let bin = |k: usize| pack(lo[k % 8][k % 3], hi[k % 8][k % 3]);
    let group = |k: usize| [bin(k), bin(k + 1), bin(k + 2), bin(k + 3)];
    let rows = [
        group(0),
        group(4),
        group(8),
        group(12),
        group(16),
        group(20),
    ];
    *rows
        .as_flattened()
        .as_flattened()
        .first_chunk::<N>()
        .unwrap()
}
