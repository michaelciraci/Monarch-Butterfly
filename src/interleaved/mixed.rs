//! Mixed-radix column transforms on four interleaved complex samples.
use super::{eight, four, sixteen, tile, Complex, FftRoots, FftScalar, Row, SimdBackend};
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

// Two overlapping tiles cover six columns. After transpose, discard the
// two columns already accounted for in the left tile.
#[inline(always)]
fn finish_six<T: FftScalar, const INVERSE: bool>(
    [a, b, c, d]: [Row<T>; 4],
    [_, _, e, f]: [Row<T>; 4],
) -> [Row<T>; 6] {
    six::<_, INVERSE>([a, b, c, d, e, f])
}

#[inline(always)]
fn six_columns<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    start: usize,
) -> [[Row<T>; 4]; 2] {
    let at = |i: usize| load(input, i * (N / 6) + start);
    let [a, b, c, d, e, f] = six::<_, INVERSE>([at(0), at(1), at(2), at(3), at(4), at(5)]);
    // Repeat the two remaining frequencies to fill the transpose. Only
    // the low half of this tile is used after the second pass.
    let e = e.twiddle::<N, INVERSE>(4, start).0;
    let f = f.twiddle::<N, INVERSE>(5, start).0;
    [
        tile::<_, N, INVERSE>([a, b, c, d], 0, start),
        T::Simd::transpose4([e, f, e, f]).map(Row),
    ]
}

#[inline(always)]
fn collect_six<T: Copy, const N: usize, const WIDTH: usize>(
    lo: [Row<T>; WIDTH],
    hi: [Row<T>; WIDTH],
) -> [Complex<T>; N] {
    let rows: [_; WIDTH] = from_fn(|i| {
        let [a, b, c, d] = lo[i].0;
        [a, b, c, d, hi[i].0[0], hi[i].0[1]]
    });
    *rows.as_flattened().first_chunk::<N>().unwrap()
}

// The same 3×4 Good-Thomas permutation as base12. Read from either the
// input matrix or the three transposed tiles of the 12×12 transform.
#[inline(always)]
fn twelve<T: FftScalar, const INVERSE: bool>(at: impl Fn(usize) -> Row<T>) -> [Row<T>; 12] {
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
fn twelve_columns<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    start: usize,
) -> [[Row<T>; 4]; 3] {
    let [a, b, c, d, e, f, g, h, i, j, k, l] =
        twelve::<_, INVERSE>(|i| load(input, i * (N / 12) + start));
    [
        tile::<_, N, INVERSE>([a, b, c, d], 0, start),
        tile::<_, N, INVERSE>([e, f, g, h], 4, start),
        tile::<_, N, INVERSE>([i, j, k, l], 8, start),
    ]
}

#[inline(always)]
pub(super) fn apply<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    if N == 24 || N == 36 {
        let [lo, hi] = six_columns::<_, N, INVERSE>(input, 0);
        if N == 24 {
            return collect_six(four::<_, INVERSE>(lo), four::<_, INVERSE>(hi));
        }
        let [lo2, hi2] = six_columns::<_, N, INVERSE>(input, 2);
        return collect_six(
            finish_six::<_, INVERSE>(lo, lo2),
            finish_six::<_, INVERSE>(hi, hi2),
        );
    }

    let left = twelve_columns::<_, N, INVERSE>(input, 0);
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
    let right = twelve_columns::<_, N, INVERSE>(input, N / 12 - 4);
    if N == 72 {
        let finish = |i: usize| finish_six::<_, INVERSE>(left[i], right[i]);
        return collect([finish(0), finish(1), finish(2)]);
    }
    if N == 96 {
        let finish = |i: usize| {
            let [a, b, c, d] = left[i];
            let [e, f, g, h] = right[i];
            eight::<_, INVERSE>([a, b, c, d, e, f, g, h])
        };
        return collect([finish(0), finish(1), finish(2)]);
    }

    let middle = twelve_columns::<_, N, INVERSE>(input, 4);
    if N == 144 {
        // Keep the three large butterflies in the caller. An outlined
        // closure materializes every intermediate tile on the stack.
        return collect([
            finish_twelve::<_, INVERSE>([left[0], middle[0], right[0]]),
            finish_twelve::<_, INVERSE>([left[1], middle[1], right[1]]),
            finish_twelve::<_, INVERSE>([left[2], middle[2], right[2]]),
        ]);
    }

    assert_eq!(N, 192);
    let third = twelve_columns::<_, N, INVERSE>(input, 8);
    let [a, b] = sixteen::<_, N, INVERSE>([left[0], middle[0], third[0], right[0]]);
    let [c, d] = sixteen::<_, N, INVERSE>([left[1], middle[1], third[1], right[1]]);
    let [e, f] = sixteen::<_, N, INVERSE>([left[2], middle[2], third[2], right[2]]);
    // sixteen returns even and odd frequencies separately.
    let pairs: [_; 8] = from_fn(|i| [a[i].0, c[i].0, e[i].0, b[i].0, d[i].0, f[i].0]);
    *pairs
        .as_flattened()
        .as_flattened()
        .first_chunk::<N>()
        .unwrap()
}

#[inline(always)]
fn finish_twelve<T: FftScalar, const INVERSE: bool>(tiles: [[Row<T>; 4]; 3]) -> [Row<T>; 12] {
    twelve::<_, INVERSE>(|j| tiles[j / 4][j % 4])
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
