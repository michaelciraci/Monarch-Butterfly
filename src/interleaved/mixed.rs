//! Mixed-radix column transforms on four interleaved complex samples.
use super::{
    eight, four, scalar_twiddle, sixteen, tile, Complex, FftRoots, FftScalar, Row, SimdBackend,
};
use core::array::from_fn;

mod coprime;
mod seven;
pub(super) mod single;

// Try first-pass butterflies in order of preference. A second pass can
// serve every compatible first pass without registering their products.
pub(super) const fn radix(n: usize) -> Option<usize> {
    let heights = [7, 11, 12, 10, 6, 3, 9, 5];
    let mut fallback = None;
    let mut i = 0;
    while i < heights.len() {
        let height = heights[i];
        i += 1;
        if !n.is_multiple_of(height) {
            continue;
        }
        match n / height {
            // Prefer the measured 6 × 11 orientation over 11 × 6.
            6 if height == 11 => continue,
            4 | 6 | 8 | 9 | 11 | 12 | 13 | 15 | 18 | 20 => return Some(height),
            // The wide output permutations support specific row counts.
            16 if matches!(height, 7 | 10 | 11 | 12) => return Some(height),
            24 if height == 7 => return Some(height),
            // Prefer the established passes when both orientations fit.
            5 | 7 | 10 if fallback.is_none() => fallback = Some(height),
            _ => {}
        }
    }
    fallback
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
    [a, b, c, d, e, f, g, h, i]: [Row<T>; 9],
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

// Odd DFTs share sums and differences of opposite samples. The two
// outputs of each pair differ only by the sign of the rotated sine sum.
#[inline(always)]
fn odd<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const LEN: usize,
    const PAIRS: usize,
>(
    at: impl Fn(usize) -> Row<T>,
) -> [Row<T>; LEN] {
    const { assert!(LEN == 2 * PAIRS + 1) }
    let x0 = at(0);
    let sums: [_; PAIRS] = unrolled(|i| at(i + 1).add(at(LEN - i - 1)));
    let diffs: [_; PAIRS] = unrolled(|i| at(i + 1).sub(at(LEN - i - 1)));
    let dc = sums.into_iter().fold(x0, Row::add);
    let bins: [_; PAIRS] = unrolled(
        #[inline(always)]
        |i| {
            let roots: [_; PAIRS] =
                unrolled(|j| scalar_twiddle::<N, true, T>((j + 1) * (i + 1) * (N / LEN)));
            let mac = |x, w, y| T::Simd::mul_add(x, T::Simd::splat(w), y);
            let mut even = x0;
            for j in 0..PAIRS {
                even = Row::combine([sums[j], even], |[x, y]| mac(x, roots[j].re, y));
            }
            let mut odd = Row::combine([diffs[0]], |[x]| {
                T::Simd::mul(x, T::Simd::splat(roots[0].im))
            });
            for j in 1..PAIRS {
                odd = Row::combine([diffs[j], odd], |[x, y]| mac(x, roots[j].im, y));
            }
            let odd = odd.turn::<INVERSE>();
            [even.add(odd), even.sub(odd)]
        },
    );
    unrolled(|k| match k {
        0 => dc,
        k if k <= PAIRS => bins[k - 1][0],
        _ => bins[LEN - 1 - k][1],
    })
}

// All first passes return up to three four-bin tiles. Extra lanes never
// mix with live bins after the transpose and are dropped at the final store.
#[cfg_attr(not(debug_assertions), inline(always))]
fn first_pass<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    at: impl Fn(usize) -> Row<T>,
) -> [Row<T>; 12] {
    #[inline(always)]
    fn pad<T: Copy, const H: usize>(bins: [Row<T>; H]) -> [Row<T>; 12] {
        from_fn(|i| bins[i.min(H - 1)])
    }
    // Fixed loads keep LLVM from outlining the larger array initializers.
    match const { radix(N) } {
        Some(3) => pad(three::<_, INVERSE>(at(0), at(1), at(2))),
        Some(5) => pad(five::<_, N, INVERSE>([at(0), at(1), at(2), at(3), at(4)])),
        Some(6) => pad(six::<_, INVERSE>([
            at(0),
            at(1),
            at(2),
            at(3),
            at(4),
            at(5),
        ])),
        Some(7) => pad(odd::<_, N, INVERSE, 7, 3>(at)),
        Some(9) => pad(nine::<_, N, INVERSE>([
            at(0),
            at(1),
            at(2),
            at(3),
            at(4),
            at(5),
            at(6),
            at(7),
            at(8),
        ])),
        Some(10) => pad(ten::<_, N, INVERSE>(at)),
        Some(11) => pad(odd::<_, N, INVERSE, 11, 5>(at)),
        Some(12) => twelve::<_, INVERSE>(at),
        _ => unreachable!(),
    }
}

// Keep each set of columns in its own frame in unoptimized builds.
#[cfg_attr(debug_assertions, inline)]
#[cfg_attr(not(debug_assertions), inline(always))]
fn columns<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    width: usize,
    start: usize,
) -> [[Row<T>; 4]; 3] {
    let [a, b, c, d, e, f, g, h, i, j, k, l] =
        first_pass::<_, N, INVERSE>(|i| load(input, i * width + start));
    // Reuse twiddled values for partial transposes. The second pass
    // discards whole unused tiles as well as the trailing padding lanes.
    match const { radix(N) } {
        Some(3) => {
            let b = b.twiddle::<N, INVERSE>(1, start).0;
            let c = c.twiddle::<N, INVERSE>(2, start).0;
            [T::Simd::transpose4([a.0, b, c, c]).map(Row); 3]
        }
        Some(5..=7) => {
            let low = tile::<_, N, INVERSE>([a, b, c, d], 0, start);
            let e = e.twiddle::<N, INVERSE>(4, start).0;
            let f = f.twiddle::<N, INVERSE>(5, start).0;
            let rows = match N / width {
                5 => [e; 4],
                6 => [e, f, e, f],
                _ => [e, f, g.twiddle::<N, INVERSE>(6, start).0, e],
            };
            [low, T::Simd::transpose4(rows).map(Row), low]
        }
        _ => [
            tile::<_, N, INVERSE>([a, b, c, d], 0, start),
            tile::<_, N, INVERSE>([e, f, g, h], 4, start),
            tile::<_, N, INVERSE>([i, j, k, l], 8, start),
        ],
    }
}

#[cfg_attr(not(debug_assertions), inline(always))]
pub(super) fn apply<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    let height = const { radix(N) }.unwrap();
    let width = N / height;
    if width == 9 {
        // Column zero needs no twiddles. Columns 1–4 and 5–8 are full tiles.
        let zero = first_pass::<_, N, INVERSE>(|i| Row([input[i * 9]; 4]));
        let left = columns::<_, N, INVERSE>(input, width, 1);
        let right = columns::<_, N, INVERSE>(input, width, 5);
        let finish = finish_nine::<_, N, INVERSE>;
        return collect([
            finish(&zero, left[0], right[0], 0),
            finish(&zero, left[1], right[1], 4),
            finish(&zero, left[2], right[2], 8),
        ]);
    }
    // Each second-pass butterfly reads logical columns in frequency order.
    // The return array fixes the width and all tile offsets at compile time.
    macro_rules! finish {
        ($at:ident => $bins:expr) => {
            return compose::<_, N, INVERSE, _>(
                input,
                #[inline(always)]
                |columns| {
                    let $at = |i| columns.get(i);
                    $bins
                },
            )
        };
    }
    match width {
        4 => finish!(at => four::<_, INVERSE>(from_fn(at))),
        5 => finish!(at => five::<_, N, INVERSE>(from_fn(at))),
        6 => finish!(at => six::<_, INVERSE>(from_fn(at))),
        7 => finish!(at => odd::<_, N, INVERSE, 7, 3>(at)),
        8 => finish!(at => eight::<_, INVERSE>(from_fn(at))),
        10 => finish!(at => ten::<_, N, INVERSE>(at)),
        11 => finish!(at => odd::<_, N, INVERSE, 11, 5>(at)),
        12 => finish!(at => twelve::<_, INVERSE>(at)),
        13 => finish!(at => odd::<_, N, INVERSE, 13, 6>(at)),
        15 => finish!(at => coprime::finish::<_, N, INVERSE, 15>(at)),
        18 => finish!(at => coprime::finish::<_, N, INVERSE, 18>(at)),
        20 => finish!(at => coprime::finish::<_, N, INVERSE, 20>(at)),
        16 | 24 if height == 7 => return seven::apply::<_, N, INVERSE>(input),
        16 => {}
        _ => unreachable!(),
    }
    let left = columns::<_, N, INVERSE>(input, width, 0);
    let right = columns::<_, N, INVERSE>(input, width, width - 4);
    let middle = columns::<_, N, INVERSE>(input, width, 4);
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

#[cfg_attr(not(debug_assertions), inline(always))]
fn finish_nine<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    zero: &[Row<T>; 12],
    [b, c, d, e]: [Row<T>; 4],
    [f, g, h, i]: [Row<T>; 4],
    base: usize,
) -> [Row<T>; 9] {
    let a = Row(from_fn(|j| zero[base + j].0[0]));
    nine::<_, N, INVERSE>([a, b, c, d, e, f, g, h, i])
}

// The last tile ends on the right edge. Overlapping columns are read
// from the earlier tile, so loads and the transpose never need a tail loop.
struct Columns<'a, T, const WIDTH: usize> {
    tiles: &'a [[[Row<T>; 4]; 3]; 5],
    group: usize,
}

impl<T: Copy, const WIDTH: usize> Columns<'_, T, WIDTH> {
    #[inline(always)]
    fn start(tile: usize) -> usize {
        (4 * tile).min(WIDTH - 4)
    }

    #[inline(always)]
    fn get(&self, i: usize) -> Row<T> {
        let tile = i / 4;
        self.tiles[tile][self.group][i - Self::start(tile)]
    }
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn compose<T: FftRoots<N>, const N: usize, const INVERSE: bool, const WIDTH: usize>(
    input: &[Complex<T>; N],
    finish: impl Fn(Columns<'_, T, WIDTH>) -> [Row<T>; WIDTH],
) -> [Complex<T>; N] {
    const { assert!(WIDTH >= 4 && WIDTH <= 20) }
    // With three rows and a coprime width, Good-Thomas replaces all the
    // twiddle products with permutations. Input n = WIDTH*a + 3*b mod N.
    let coprime =
        !cfg!(feature = "planner-audit-twiddled") && N == 3 * WIDTH && !WIDTH.is_multiple_of(3);
    let tiles = unrolled(
        #[inline(always)]
        |i| {
            let start = Columns::<T, WIDTH>::start(i);
            if coprime {
                let row = |a: usize| Row(from_fn(|b| input[(WIDTH * a + 3 * (start + b)) % N]));
                let [a, b, c] = three::<_, INVERSE>(row(0), row(1), row(2));
                [T::Simd::transpose4([a.0, b.0, c.0, c.0]).map(Row); 3]
            } else {
                columns::<_, N, INVERSE>(input, WIDTH, start)
            }
        },
    );
    if coprime {
        // Output k comes from column k mod WIDTH and lane k mod 3.
        let bins = finish(Columns {
            tiles: &tiles,
            group: 0,
        });
        let groups: [[_; 3]; WIDTH] =
            unrolled(|i| from_fn(|lane| bins[(3 * i + lane) % WIDTH].0[lane]));
        return *groups.as_flattened().first_chunk::<N>().unwrap();
    }
    collect(unrolled(
        #[inline(always)]
        |group| {
            finish(Columns {
                tiles: &tiles,
                group,
            })
        },
    ))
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
    if N == 3 * WIDTH {
        // Array::map can outline the padding removal and copy the whole result.
        let rows: [_; WIDTH] = unrolled(|i| {
            let Row([x, y, z, _]) = a[i];
            [x, y, z]
        });
        return *rows.as_flattened().first_chunk::<N>().unwrap();
    }
    if N == 5 * WIDTH {
        let rows: [_; WIDTH] = pack_rows(|i| {
            let [p, q, r, s] = a[i].0;
            [p, q, r, s, b[i].0[0]]
        });
        return *rows.as_flattened().first_chunk::<N>().unwrap();
    }
    if N == 6 * WIDTH {
        return collect_six(a, b);
    }
    if N == 7 * WIDTH {
        return seven::collect(a, b);
    }
    if N == 9 * WIDTH {
        let packed: [_; WIDTH] = pack_rows(|i| {
            let [p, q, r, s] = a[i].0;
            let [t, u, v, w] = b[i].0;
            [p, q, r, s, t, u, v, w, c[i].0[0]]
        });
        return *packed.as_flattened().first_chunk::<N>().unwrap();
    }
    if N == 10 * WIDTH {
        let rows: [_; WIDTH] = pack_rows(|i| pack_ten(a[i], b[i], c[i]));
        return *rows.as_flattened().first_chunk::<N>().unwrap();
    }
    if N == 11 * WIDTH {
        let rows: [_; WIDTH] = pack_rows(|i| pack_eleven(a[i], b[i], c[i]));
        return *rows.as_flattened().first_chunk::<N>().unwrap();
    }
    let rows: [_; WIDTH] = pack_rows(|i| [a[i].0, b[i].0, c[i].0]);
    *rows
        .as_flattened()
        .as_flattened()
        .first_chunk::<N>()
        .unwrap()
}

// Small output rows already unroll well. The wider passes need fixed
// indices to avoid a separate packing loop and a full output copy.
#[inline(always)]
fn pack_rows<T: Copy, const WIDTH: usize>(f: impl Fn(usize) -> T) -> [T; WIDTH] {
    if WIDTH <= 12 {
        from_fn(f)
    } else {
        unrolled(f)
    }
}

// LLVM otherwise outlines the larger butterfly and output arrays, spilling
// whole tiles to the stack. Keep the indices visible to the optimizer.
#[inline(always)]
fn unrolled<T: Copy, const K: usize>(mut f: impl FnMut(usize) -> T) -> [T; K] {
    const { assert!(K > 0 && K <= 20) }
    if cfg!(debug_assertions) {
        return from_fn(f);
    }
    let mut out = [f(0); K];
    macro_rules! fill {
        ($($i:literal),*) => { $(if K > $i { out[$i] = f($i); })* };
    }
    fill!(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19);
    out
}
