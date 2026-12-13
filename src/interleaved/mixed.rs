//! Mixed-radix column transforms on four interleaved complex samples.
use super::{eight, four, tile, Complex, FftRoots, FftScalar, Row, SimdBackend};
use core::array::from_fn;

#[inline(always)]
fn three<T: FftScalar, const INVERSE: bool>(a: Row<T>, b: Row<T>, c: Row<T>) -> [Row<T>; 3] {
    let sum = b.add(c);
    let even = Row::combine([sum, a], |[s, a]| {
        T::Simd::mul_add(s, T::Simd::splat(-T::HALF), a)
    });
    let odd = Row::combine([b.sub(c).turn::<INVERSE>()], |[d]| {
        T::Simd::mul(d, T::Simd::splat(T::SQRT3_OVER_2))
    });
    [a.add(sum), even.add(odd), even.sub(odd)]
}

// Good-Thomas with n = 3a + 2b (mod 6) and k indexed by (k mod 2, k mod 3).
#[inline(always)]
fn six<T: FftScalar, const INVERSE: bool>([a, b, c, d, e, f]: [Row<T>; 6]) -> [Row<T>; 6] {
    let even = three::<_, INVERSE>(a.add(d), c.add(f), e.add(b));
    let odd = three::<_, INVERSE>(a.sub(d), c.sub(f), e.sub(b));
    [even[0], odd[1], even[2], odd[0], even[1], odd[2]]
}

#[inline(always)]
fn load<T: FftScalar, const N: usize>(input: &[Complex<T>; N], offset: usize) -> Row<T> {
    Row(from_fn(|j| input[offset + j]))
}

// The same 3×4 Good-Thomas permutation as base12, followed immediately by
// the outer twiddles and the three transposes for this group of columns.
#[inline(always)]
fn twelve<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    start: usize,
) -> [[Row<T>; 4]; 3] {
    let at = |i: usize| load(input, i * (N / 12) + start);
    let a = four::<_, INVERSE>([at(0), at(3), at(6), at(9)]);
    let b = four::<_, INVERSE>([at(4), at(7), at(10), at(1)]);
    let c = four::<_, INVERSE>([at(8), at(11), at(2), at(5)]);
    let column = |j: usize| three::<_, INVERSE>(a[j], b[j], c[j]);
    let [a, b, c, d] = [column(0), column(1), column(2), column(3)];
    [
        tile::<_, N, INVERSE>([a[0], b[1], c[2], d[0]], 0, start),
        tile::<_, N, INVERSE>([a[1], b[2], c[0], d[1]], 4, start),
        tile::<_, N, INVERSE>([a[2], b[0], c[1], d[2]], 8, start),
    ]
}

#[inline(always)]
pub(super) fn apply<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    if N == 24 {
        let [a, b, c, d, e, f] = six::<_, INVERSE>(from_fn(|i| load(input, 4 * i)));
        let lo = four::<_, INVERSE>(tile::<_, N, INVERSE>([a, b, c, d], 0, 0));
        // Only two frequencies remain. Duplicate them for the transpose
        // and keep the low half of each row after the second pass.
        let e = e.twiddle::<N, INVERSE>(4, 0).0;
        let f = f.twiddle::<N, INVERSE>(5, 0).0;
        let hi = four::<_, INVERSE>(T::Simd::transpose4([e, f, e, f]).map(Row));
        let rows: [_; 4] = from_fn(|i| {
            let [a, b, c, d] = lo[i].0;
            [a, b, c, d, hi[i].0[0], hi[i].0[1]]
        });
        return *rows.as_flattened().first_chunk::<N>().unwrap();
    }

    let left = twelve::<_, N, INVERSE>(input, 0);
    if N == 48 {
        // Array::map outlines each f64 butterfly and spills the tiles on ARM.
        let [a, b, c] = left;
        return collect([
            four::<_, INVERSE>(a),
            four::<_, INVERSE>(b),
            four::<_, INVERSE>(c),
        ]);
    }

    // The final four columns start at 2 for width six and 4 for width
    // eight. At width six discard the overlapping columns after transpose.
    let right = twelve::<_, N, INVERSE>(input, N / 12 - 4);
    if N == 72 {
        let finish = |i: usize| {
            let [a, b, c, d] = left[i];
            let [_, _, e, f] = right[i];
            six::<_, INVERSE>([a, b, c, d, e, f])
        };
        return collect([finish(0), finish(1), finish(2)]);
    }
    assert_eq!(N, 96);
    let finish = |i: usize| {
        let [a, b, c, d] = left[i];
        let [e, f, g, h] = right[i];
        eight::<_, INVERSE>([a, b, c, d, e, f, g, h])
    };
    collect([finish(0), finish(1), finish(2)])
}

#[inline(always)]
fn collect<T: Copy, const N: usize, const WIDTH: usize>(
    [a, b, c]: [[Row<T>; WIDTH]; 3],
) -> [Complex<T>; N] {
    let rows: [_; WIDTH] = from_fn(|i| [a[i].0, b[i].0, c[i].0]);
    *rows
        .as_flattened()
        .as_flattened()
        .first_chunk::<N>()
        .unwrap()
}
