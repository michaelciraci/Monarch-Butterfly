//! Mixed-radix column transforms on four interleaved complex samples.
use super::{eight, four, scalar_twiddle, sixteen, Complex, FftRoots, FftScalar, Row, SimdBackend};
use core::array::from_fn;

mod coprime;
mod seven;
pub(super) mod single;

// Try first-pass butterflies in order of preference. A second pass can
// serve every compatible first pass without registering their products.
pub(super) const fn radix(n: usize) -> Option<usize> {
    let heights = [7, 11, 12, 10, 6, 3, 9, 5, 13, 2, 4];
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
            // Reuse the large odd second passes with power-of-two rows.
            17 | 19 | 23 | 29 | 31 => return Some(height),
            5 | 7 | 11 | 13 if height == 2 && fallback.is_none() => return Some(height),
            _ if matches!(height, 2 | 4) => continue,
            4 | 6 | 8 | 9 | 11 | 12 | 13 | 15 | 18 | 20 => return Some(height),
            // The wide output permutations support specific row counts.
            16 if matches!(height, 7 | 10 | 11 | 12) => return Some(height),
            24 if height == 7 => return Some(height),
            // Prefer the established passes when both orientations fit.
            5 | 7 | 10 | 14 | 21 | 28 if fallback.is_none() => fallback = Some(height),
            _ => {}
        }
    }
    fallback
}

// The monomorphizer also visits unreachable callers for non-mixed lengths.
// Keep the dispatch key a scalar so it can discard the unused match arms.
const fn height(n: usize) -> usize {
    match radix(n) {
        Some(h) => h,
        None => 0,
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

// Use a 3×4 Good-Thomas permutation. Read from either the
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

// The single-column schedule pads its scratch buffer. The tiled schedule
// uses exactly HEIGHT rows, including for the larger odd butterflies.
#[cfg_attr(not(debug_assertions), inline(always))]
fn first_pass<T: FftRoots<N>, const N: usize, const INVERSE: bool, const HEIGHT: usize>(
    at: impl Fn(usize) -> Row<T>,
) -> [Row<T>; HEIGHT] {
    #[inline(always)]
    fn pad<T: Copy, const H: usize, const CAP: usize>(bins: [Row<T>; H]) -> [Row<T>; CAP] {
        assert!(H <= CAP);
        from_fn(|i| bins[i.min(H - 1)])
    }
    // Fixed loads keep LLVM from outlining the larger array initializers.
    match const { height(N) } {
        2 => {
            let (a, b) = (at(0), at(1));
            pad([a.add(b), a.sub(b)])
        }
        3 => pad(three::<_, INVERSE>(at(0), at(1), at(2))),
        4 => pad(four::<_, INVERSE>(unrolled(at))),
        5 => pad(five::<_, N, INVERSE>([at(0), at(1), at(2), at(3), at(4)])),
        6 => pad(six::<_, INVERSE>([
            at(0),
            at(1),
            at(2),
            at(3),
            at(4),
            at(5),
        ])),
        7 => pad(odd::<_, N, INVERSE, 7, 3>(at)),
        9 => pad(nine::<_, N, INVERSE>([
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
        10 => pad(ten::<_, N, INVERSE>(at)),
        11 => pad(odd::<_, N, INVERSE, 11, 5>(at)),
        12 => pad(twelve::<_, INVERSE>(at)),
        13 => pad(odd::<_, N, INVERSE, 13, 6>(at)),
        _ => unreachable!(),
    }
}

// Keep each set of columns in its own frame in unoptimized builds.
#[cfg_attr(debug_assertions, inline)]
#[cfg_attr(not(debug_assertions), inline(always))]
fn columns<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const HEIGHT: usize,
    const GROUPS: usize,
>(
    input: &[Complex<T>; N],
    width: usize,
    start: usize,
) -> [[Row<T>; 4]; GROUPS] {
    let bins = first_pass::<_, N, INVERSE, HEIGHT>(|i| load(input, i * width + start));
    unrolled(
        #[inline(always)]
        |group| {
            let base = 4 * group;
            // Keep the twiddle indices constant. On AVX, from_fn can
            // outline this loop and spill the whole tile. Padding repeats
            // the last live bin and is discarded at the final store.
            let rows = unrolled(|lane| {
                let i = (base + lane).min(HEIGHT - 1);
                bins[i].twiddle::<N, INVERSE>(i, start).0
            });
            T::Simd::transpose4(rows).map(Row)
        },
    )
}

#[cfg_attr(not(debug_assertions), inline(always))]
pub(super) fn apply<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    // Carry the tile count as a separate const because stable Rust
    // cannot use HEIGHT.div_ceil(4) as a generic array length.
    macro_rules! dispatch {
        ($($height:literal),*) => {
            match const { height(N) } {
                $($height => plan::<_, N, INVERSE, $height, { ($height as usize).div_ceil(4) }>(input),)*
                _ => unreachable!(),
            }
        };
    }
    dispatch!(2, 3, 4, 5, 6, 7, 9, 10, 11, 12, 13)
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn plan<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const HEIGHT: usize,
    const GROUPS: usize,
>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    let width = const { N / HEIGHT };
    if const { N == 9 * HEIGHT } {
        // Column zero needs no twiddles. Columns 1–4 and 5–8 are full tiles.
        let zero = first_pass::<_, N, INVERSE, HEIGHT>(|i| Row([input[i * 9]; 4]));
        let left = columns::<_, N, INVERSE, HEIGHT, GROUPS>(input, width, 1);
        let right = columns::<_, N, INVERSE, HEIGHT, GROUPS>(input, width, 5);
        return collect::<_, N, HEIGHT, 9, GROUPS>(unrolled(
            #[inline(always)]
            |group| {
                let a = Row(from_fn(|lane| {
                    zero[(4 * group + lane).min(HEIGHT - 1)].0[0]
                }));
                let [b, c, d, e] = left[group];
                let [f, g, h, i] = right[group];
                nine::<_, N, INVERSE>([a, b, c, d, e, f, g, h, i])
            },
        ));
    }
    // Each second-pass butterfly reads logical columns in frequency order.
    // The return array fixes the width and all tile offsets at compile time.
    macro_rules! finish {
        ($at:ident, $($width:literal => $bins:expr),+ $(,)?) => {
            match const { N / HEIGHT } {
                $($width => return compose::<_, N, INVERSE, HEIGHT, $width, GROUPS, { ($width as usize).div_ceil(4) }>(
                    input,
                    #[inline(always)]
                    |columns| {
                        let $at = |i| columns.get(i);
                        $bins
                    },
                ),)+
                16 | 24 if HEIGHT == 7 => return seven::apply::<_, N, INVERSE>(input),
                16 => {}
                _ => unreachable!(),
            }
        };
    }
    finish!(at,
        4 => four::<_, INVERSE>(from_fn(at)),
        5 => five::<_, N, INVERSE>(from_fn(at)),
        6 => six::<_, INVERSE>(from_fn(at)),
        7 => odd::<_, N, INVERSE, 7, 3>(at),
        8 => eight::<_, INVERSE>(from_fn(at)),
        10 => ten::<_, N, INVERSE>(at),
        11 => odd::<_, N, INVERSE, 11, 5>(at),
        12 => twelve::<_, INVERSE>(at),
        13 => odd::<_, N, INVERSE, 13, 6>(at),
        14 => coprime::finish::<_, N, INVERSE, 14>(at),
        15 => coprime::finish::<_, N, INVERSE, 15>(at),
        17 => odd::<_, N, INVERSE, 17, 8>(at),
        18 => coprime::finish::<_, N, INVERSE, 18>(at),
        19 => odd::<_, N, INVERSE, 19, 9>(at),
        20 => coprime::finish::<_, N, INVERSE, 20>(at),
        21 => coprime::finish::<_, N, INVERSE, 21>(at),
        23 => odd::<_, N, INVERSE, 23, 11>(at),
        28 => coprime::finish::<_, N, INVERSE, 28>(at),
        29 => odd::<_, N, INVERSE, 29, 14>(at),
        31 => odd::<_, N, INVERSE, 31, 15>(at),
    );
    let left = columns::<_, N, INVERSE, HEIGHT, GROUPS>(input, width, 0);
    let right = columns::<_, N, INVERSE, HEIGHT, GROUPS>(input, width, width - 4);
    let middle = columns::<_, N, INVERSE, HEIGHT, GROUPS>(input, width, 4);
    let third = columns::<_, N, INVERSE, HEIGHT, GROUPS>(input, width, 8);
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

// The last tile ends on the right edge. Overlapping columns are read
// from the earlier tile, so loads and the transpose never need a tail loop.
struct Columns<'a, T, const WIDTH: usize, const GROUPS: usize> {
    tiles: &'a [[[Row<T>; 4]; GROUPS]],
    group: usize,
}

impl<T: Copy, const WIDTH: usize, const GROUPS: usize> Columns<'_, T, WIDTH, GROUPS> {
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

const fn use_coprime(height: usize, width: usize, lanes: usize) -> bool {
    // With two or three rows and a coprime width, Good-Thomas replaces all the
    // twiddle products with permutations. Input n = WIDTH*a + HEIGHT*b mod N.
    // With the AVX backend and AVX-512 enabled, LLVM turns the strided
    // input permutation into expensive masked loads. Keep contiguous
    // columns on that target. The layout audit measures both schedules.
    let masked_loads = cfg!(all(
        not(feature = "simd-audit-sse2"),
        target_feature = "avx512f"
    ));
    // For two rows, the permutation won on NEON only when a vector
    // holds one complex sample. Wider vectors favor contiguous loads.
    let prefer_permutation = match height {
        2 => lanes == 2,
        3 => !masked_loads,
        _ => false,
    };
    matches!(height, 2 | 3)
        && !width.is_multiple_of(height)
        && !cfg!(feature = "planner-audit-twiddled")
        && (prefer_permutation || cfg!(feature = "planner-audit-coprime"))
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn compose<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const HEIGHT: usize,
    const WIDTH: usize,
    const GROUPS: usize,
    const TILES: usize,
>(
    input: &[Complex<T>; N],
    finish: impl Fn(Columns<'_, T, WIDTH, GROUPS>) -> [Row<T>; WIDTH],
) -> [Complex<T>; N] {
    const { assert!(WIDTH >= 4 && WIDTH <= 31) }
    let tiles: [_; TILES] = unrolled(
        #[inline(always)]
        |i| {
            let start = Columns::<T, WIDTH, GROUPS>::start(i);
            if const { use_coprime(HEIGHT, WIDTH, T::Simd::LANES) } {
                let row =
                    |a: usize| Row(from_fn(|b| input[(WIDTH * a + HEIGHT * (start + b)) % N]));
                let bins = first_pass::<_, N, INVERSE, HEIGHT>(row);
                let rows = unrolled(|i| bins[i.min(HEIGHT - 1)].0);
                [T::Simd::transpose4(rows).map(Row); GROUPS]
            } else {
                columns::<_, N, INVERSE, HEIGHT, GROUPS>(input, WIDTH, start)
            }
        },
    );
    if const { use_coprime(HEIGHT, WIDTH, T::Simd::LANES) } {
        // Output k comes from column k mod WIDTH and lane k mod HEIGHT.
        let bins = finish(Columns {
            tiles: &tiles,
            group: 0,
        });
        let groups: [[_; HEIGHT]; WIDTH] =
            unrolled(|i| from_fn(|lane| bins[(HEIGHT * i + lane) % WIDTH].0[lane]));
        return *groups.as_flattened().first_chunk::<N>().unwrap();
    }
    collect::<_, N, HEIGHT, WIDTH, GROUPS>(unrolled(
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
fn collect<
    T: Copy,
    const N: usize,
    const HEIGHT: usize,
    const WIDTH: usize,
    const GROUPS: usize,
>(
    groups: [[Row<T>; WIDTH]; GROUPS],
) -> [Complex<T>; N] {
    // The transpose kept one independent output bin per lane. Only
    // emit the live lanes, interleaved in natural frequency order.
    let rows: [[_; HEIGHT]; WIDTH] = unrolled(
        #[inline(always)]
        |i| unrolled(|j| groups[j / 4][i].0[j % 4]),
    );
    *rows.as_flattened().first_chunk::<N>().unwrap()
}

// LLVM otherwise outlines the larger butterfly and output arrays, spilling
// whole tiles to the stack. Keep the indices visible to the optimizer.
#[inline(always)]
fn unrolled<T: Copy, const K: usize>(mut f: impl FnMut(usize) -> T) -> [T; K] {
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
