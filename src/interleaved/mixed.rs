//! Mixed-radix column transforms on four interleaved complex samples.
use super::{
    eight, four, scalar_twiddle, sixteen, tile, Complex, FftRoots, FftScalar, Row, SimdBackend,
};
use core::array::from_fn;

mod seven;

const fn radix(n: usize) -> Option<usize> {
    match n {
        12 | 27 => Some(3),
        24 | 36 | 54 => Some(6),
        56 | 84 | 112 | 168 => Some(7),
        40 | 60 | 80 | 120 | 160 => Some(10),
        44 | 88 | 132 | 176 => Some(11),
        48 | 72 | 96 | 144 | 192 => Some(12),
        _ => None,
    }
}

pub(super) const fn supports(n: usize) -> bool {
    radix(n).is_some()
}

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

// Three radix-3 transforms down the columns of a 3×3 matrix, followed by
// three across the rows. Each lane holds an independent 9-point transform.
#[inline(always)]
fn nine<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    a: Row<T>,
    [b, c, d, e]: [Row<T>; 4],
    [f, g, h, i]: [Row<T>; 4],
) -> [Row<T>; 9] {
    let u = three::<_, INVERSE>(a, d, g);
    let v = three::<_, INVERSE>(b, e, h);
    let w = three::<_, INVERSE>(c, f, i);
    let root = |k: usize| [scalar_twiddle::<N, INVERSE, T>(k * (N / 9)); 4];
    let x = three::<_, INVERSE>(u[0], v[0], w[0]);
    let y = three::<_, INVERSE>(u[1], v[1].mul_roots(root(1)), w[1].mul_roots(root(2)));
    let z = three::<_, INVERSE>(u[2], v[2].mul_roots(root(2)), w[2].mul_roots(root(4)));
    [x[0], y[0], z[0], x[1], y[1], z[1], x[2], y[2], z[2]]
}

#[inline(always)]
fn three_columns<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    start: usize,
) -> [Row<T>; 4] {
    let at = |i: usize| load(input, i * 9 + start);
    let [a, b, c] = three::<_, INVERSE>(at(0), at(1), at(2));
    let b = b.twiddle::<N, INVERSE>(1, start).0;
    let c = c.twiddle::<N, INVERSE>(2, start).0;
    T::Simd::transpose4([a.0, b, c, c]).map(Row)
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
fn five<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    [a, b, c, d, e]: [Row<T>; 5],
) -> [Row<T>; 5] {
    let w1 = scalar_twiddle::<N, true, T>(N / 5);
    let w2 = scalar_twiddle::<N, true, T>(2 * (N / 5));
    let (s1, s2) = (b.add(e), c.add(d));
    let (d1, d2) = (b.sub(e), c.sub(d));
    // Bins k and 5-k share the cosine sum and have opposite sine terms.
    let cosine = |p, q| {
        Row::combine([a, s1, s2], |[x, y, z]| {
            let t = T::Simd::mul_add(y, T::Simd::splat(p), x);
            T::Simd::mul_add(z, T::Simd::splat(q), t)
        })
    };
    let sine = |p, q| {
        Row::combine([d1, d2], |[y, z]| {
            let t = T::Simd::mul(y, T::Simd::splat(p));
            T::Simd::mul_add(z, T::Simd::splat(q), t)
        })
        .turn::<INVERSE>()
    };
    let (c1, c2) = (cosine(w1.re, w2.re), cosine(w2.re, w1.re));
    let (s1_rot, s2_rot) = (sine(w1.im, w2.im), sine(w2.im, -w1.im));
    [
        a.add(s1).add(s2),
        c1.add(s1_rot),
        c2.add(s2_rot),
        c2.sub(s2_rot),
        c1.sub(s1_rot),
    ]
}

// Good-Thomas with n = 5a + 2b (mod 10). Bin k uses (k mod 2, k mod 5).
#[inline(always)]
fn ten<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    at: impl Fn(usize) -> Row<T>,
) -> [Row<T>; 10] {
    let [a, b, c, d, e] = [at(0), at(2), at(4), at(6), at(8)];
    let [f, g, h, i, j] = [at(5), at(7), at(9), at(1), at(3)];
    let even = five::<_, N, INVERSE>([a.add(f), b.add(g), c.add(h), d.add(i), e.add(j)]);
    let odd = five::<_, N, INVERSE>([a.sub(f), b.sub(g), c.sub(h), d.sub(i), e.sub(j)]);
    [
        even[0], odd[1], even[2], odd[3], even[4], odd[0], even[1], odd[2], even[3], odd[4],
    ]
}

// Each pair of bins k and 11-k shares the cosine sum. Only the sign of
// the rotated sine sum changes. Keep the four columns in complex pairs.
#[inline(always)]
fn bin_pair<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    x0: Row<T>,
    sums: &[Row<T>; 5],
    diffs: &[Row<T>; 5],
    k: usize,
) -> [Row<T>; 2] {
    // Use positive sines here. turn() below applies the transform direction.
    let root = |j| scalar_twiddle::<N, true, T>(j * k * (N / 11));
    let [a, b, c, d, e] = [root(1), root(2), root(3), root(4), root(5)];
    let mac = |x, w, y| T::Simd::mul_add(x, T::Simd::splat(w), y);
    let [s1, s2, s3, s4, s5] = *sums;
    let even = Row::combine([x0, s1, s2, s3, s4, s5], |[x, p, q, r, s, t]| {
        let x = mac(p, a.re, x);
        let x = mac(q, b.re, x);
        let x = mac(r, c.re, x);
        let x = mac(s, d.re, x);
        mac(t, e.re, x)
    });
    let odd = Row::combine(*diffs, |[p, q, r, s, t]| {
        let x = T::Simd::mul(p, T::Simd::splat(a.im));
        let x = mac(q, b.im, x);
        let x = mac(r, c.im, x);
        let x = mac(s, d.im, x);
        mac(t, e.im, x)
    })
    .turn::<INVERSE>();
    [even.add(odd), even.sub(odd)]
}

#[inline(always)]
fn eleven<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    at: impl Fn(usize) -> Row<T>,
) -> [Row<T>; 12] {
    let x0 = at(0);
    let pair = |i: usize| {
        let (a, b) = (at(i), at(11 - i));
        (a.add(b), a.sub(b))
    };
    let (s1, d1) = pair(1);
    let (s2, d2) = pair(2);
    let (s3, d3) = pair(3);
    let (s4, d4) = pair(4);
    let (s5, d5) = pair(5);
    let sums = [s1, s2, s3, s4, s5];
    let diffs = [d1, d2, d3, d4, d5];
    let y0 = x0.add(s1).add(s2).add(s3).add(s4).add(s5);
    let [y1, y10] = bin_pair::<_, N, INVERSE>(x0, &sums, &diffs, 1);
    let [y2, y9] = bin_pair::<_, N, INVERSE>(x0, &sums, &diffs, 2);
    let [y3, y8] = bin_pair::<_, N, INVERSE>(x0, &sums, &diffs, 3);
    let [y4, y7] = bin_pair::<_, N, INVERSE>(x0, &sums, &diffs, 4);
    let [y5, y6] = bin_pair::<_, N, INVERSE>(x0, &sums, &diffs, 5);
    // Pad only the last transpose. The second pass operates independently
    // on each lane, and the padding is dropped when collecting the result.
    [y0, y1, y2, y3, y4, y5, y6, y7, y8, y9, y10, y0]
}

// Keep each set of columns in its own frame in unoptimized builds.
#[cfg_attr(debug_assertions, inline)]
#[cfg_attr(not(debug_assertions), inline(always))]
fn columns<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    width: usize,
    start: usize,
) -> [[Row<T>; 4]; 3] {
    let at = |i: usize| load(input, i * width + start);
    let [a, b, c, d, e, f, g, h, i, j, k, l] = if N == 10 * width {
        let [a, b, c, d, e, f, g, h, i, j] = ten::<_, N, INVERSE>(at);
        [a, b, c, d, e, f, g, h, i, j, a, b]
    } else if N == 11 * width {
        eleven::<_, N, INVERSE>(at)
    } else {
        twelve::<_, INVERSE>(at)
    };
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
    if N == 12 {
        // Good-Thomas: n = 4a + 3b mod 12, k maps to (k mod 3, k mod 4).
        let row = |a: usize| Row(from_fn(|b| input[(4 * a + 3 * b) % 12]));
        let [a, b, c] = three::<_, INVERSE>(row(0), row(1), row(2));
        // Duplicate the last row to fill the tile. The output uses only three lanes.
        let columns = T::Simd::transpose4([a.0, b.0, c.0, c.0]);
        let bins = four::<_, INVERSE>(columns.map(Row));
        return from_fn(|k| bins[k % 4].0[k % 3]);
    }
    if N == 27 || N == 54 {
        // Column zero needs no twiddles. Broadcast its inputs, then keep
        // one lane per bin. Columns 1–4 and 5–8 fill two complete tiles.
        let at = |i: usize| Row([input[9 * i]; 4]);
        if N == 27 {
            let columns = three_columns::<_, N, INVERSE>;
            let [a, b, c] = three::<_, INVERSE>(at(0), at(1), at(2));
            let first = Row([a.0[0], b.0[0], c.0[0], c.0[0]]);
            let bins = nine::<_, N, INVERSE>(first, columns(input, 1), columns(input, 5));
            // Drop the padding lane before flattening to avoid a packing loop.
            let rows = bins.map(|Row([a, b, c, _])| [a, b, c]);
            return *rows.as_flattened().first_chunk::<N>().unwrap();
        }
        let columns = six_columns::<_, N, INVERSE>;
        let [a, b, c, d, e, f] = six::<_, INVERSE>([at(0), at(1), at(2), at(3), at(4), at(5)]);
        let lo = Row([a.0[0], b.0[0], c.0[0], d.0[0]]);
        let hi = Row([e.0[0], f.0[0], e.0[0], f.0[0]]);
        let [left_lo, left_hi] = columns(input, 1);
        let [right_lo, right_hi] = columns(input, 5);
        return collect_six(
            nine::<_, N, INVERSE>(lo, left_lo, right_lo),
            nine::<_, N, INVERSE>(hi, left_hi, right_hi),
        );
    }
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

    let height = radix(N).unwrap();
    if height == 7 {
        return seven::apply::<_, N, INVERSE>(input);
    }
    let width = N / height;
    let left = columns::<_, N, INVERSE>(input, width, 0);
    if width == 4 {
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
    let right = columns::<_, N, INVERSE>(input, width, width - 4);
    if width == 6 {
        let finish = |i: usize| finish_six::<_, INVERSE>(left[i], right[i]);
        return collect([finish(0), finish(1), finish(2)]);
    }
    if width == 8 {
        let finish = |i: usize| {
            let [a, b, c, d] = left[i];
            let [e, f, g, h] = right[i];
            eight::<_, INVERSE>([a, b, c, d, e, f, g, h])
        };
        return collect([finish(0), finish(1), finish(2)]);
    }

    let middle = columns::<_, N, INVERSE>(input, width, 4);
    if width == 12 {
        // Keep the three large butterflies in the caller. An outlined
        // closure materializes every intermediate tile on the stack.
        return collect([
            finish_twelve::<_, INVERSE>([left[0], middle[0], right[0]]),
            finish_twelve::<_, INVERSE>([left[1], middle[1], right[1]]),
            finish_twelve::<_, INVERSE>([left[2], middle[2], right[2]]),
        ]);
    }

    assert_eq!(width, 16);
    let third = columns::<_, N, INVERSE>(input, width, 8);
    let [a, b] = sixteen::<_, N, INVERSE>([left[0], middle[0], third[0], right[0]]);
    let [c, d] = sixteen::<_, N, INVERSE>([left[1], middle[1], third[1], right[1]]);
    let [e, f] = sixteen::<_, N, INVERSE>([left[2], middle[2], third[2], right[2]]);
    // sixteen returns even and odd frequencies separately.
    if N == 10 * 16 {
        // Fixed indices avoid a packing loop and full output copy on ARM.
        let pair = |i: usize| [pack_ten(a[i], c[i], e[i]), pack_ten(b[i], d[i], f[i])];
        let pairs = [
            pair(0),
            pair(1),
            pair(2),
            pair(3),
            pair(4),
            pair(5),
            pair(6),
            pair(7),
        ];
        return *pairs
            .as_flattened()
            .as_flattened()
            .first_chunk::<N>()
            .unwrap();
    }
    if N == 11 * 16 {
        let pairs: [_; 8] =
            from_fn(|i| [pack_eleven(a[i], c[i], e[i]), pack_eleven(b[i], d[i], f[i])]);
        return *pairs
            .as_flattened()
            .as_flattened()
            .first_chunk::<N>()
            .unwrap();
    }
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
fn pack_ten<T>(
    Row([a, b, c, d]): Row<T>,
    Row([e, f, g, h]): Row<T>,
    Row([i, j, _, _]): Row<T>,
) -> [Complex<T>; 10] {
    [a, b, c, d, e, f, g, h, i, j]
}

#[inline(always)]
fn pack_eleven<T>(
    Row([a, b, c, d]): Row<T>,
    Row([e, f, g, h]): Row<T>,
    Row([i, j, k, _]): Row<T>,
) -> [Complex<T>; 11] {
    [a, b, c, d, e, f, g, h, i, j, k]
}

#[inline(always)]
fn collect<T: Copy, const N: usize, const WIDTH: usize>(
    [a, b, c]: [[Row<T>; WIDTH]; 3],
) -> [Complex<T>; N] {
    if N == 10 * WIDTH {
        let rows: [_; WIDTH] = from_fn(|i| pack_ten(a[i], b[i], c[i]));
        return *rows.as_flattened().first_chunk::<N>().unwrap();
    }
    if N == 11 * WIDTH {
        let rows: [_; WIDTH] = from_fn(|i| pack_eleven(a[i], b[i], c[i]));
        return *rows.as_flattened().first_chunk::<N>().unwrap();
    }
    let rows: [_; WIDTH] = from_fn(|i| [a[i].0, b[i].0, c[i].0]);
    *rows
        .as_flattened()
        .as_flattened()
        .first_chunk::<N>()
        .unwrap()
}
