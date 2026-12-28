//! The two passes, with one full register of samples per value.
use super::schedule::height;
use crate::butterflies::{inlined_butterfly, unrolled};
use crate::planner::Kernel;
use crate::roots::scalar_twiddle;
use crate::simd::interleaved::{Interleaved, load, store};
use crate::with_const::with_const;
use crate::{Complex, FftScalar, Vector};
use core::array::from_fn;

// The literal widths are there because stable Rust rejects `H.div_ceil(L)` for a generic L.
pub(super) const fn kernel<T: FftScalar, V: Vector<T>, const N: usize, const INVERSE: bool>()
-> Kernel<T, N> {
    let samples = V::LANES / 2;
    let rows = height(N, samples).expect("a length with two butterflies");
    with_const!(const H = rows; match samples {
        1 => with_width::<T, V, N, INVERSE, H, 1, H>(),
        2 => with_width::<T, V, N, INVERSE, H, 2, { H.div_ceil(2) }>(),
        4 => with_width::<T, V, N, INVERSE, H, 4, { H.div_ceil(4) }>(),
        8 => with_width::<T, V, N, INVERSE, H, 8, { H.div_ceil(8) }>(),
        _ => panic!("unexpected vector width"),
    })
}

const fn with_width<
    T: FftScalar,
    V: Vector<T>,
    const N: usize,
    const INVERSE: bool,
    const H: usize,
    const L: usize,
    const TILES: usize,
>() -> Kernel<T, N> {
    with_const!(const C = N / H; match L {
        1 => apply::<T, V, N, INVERSE, H, C, L, C, TILES>,
        2 => apply::<T, V, N, INVERSE, H, C, L, { C.div_ceil(2) }, TILES>,
        4 => apply::<T, V, N, INVERSE, H, C, L, { C.div_ceil(4) }, TILES>,
        8 => apply::<T, V, N, INVERSE, H, C, L, { C.div_ceil(8) }, TILES>,
        _ => panic!("unexpected vector width"),
    })
}

/// Earlier rows can load past their end into the next row. For any row too
/// close to the end, shuffle from the last full register instead.
#[inline(always)]
fn load_last_row<T: FftScalar, V: Vector<T>, const L: usize>(
    input: &[Complex<T>],
    remaining: usize,
) -> V {
    let end = load::<T, V, L>(&input[input.len() - L..]);
    end.pick(
        end,
        #[inline(always)]
        |i| (i + 2 * (L - remaining)) % (2 * L),
    )
}

/// Multiplies row `row` of the L columns from `start` on by their twiddles.
#[inline(always)]
fn twiddle<T: FftScalar, V: Vector<T>, const N: usize, const INVERSE: bool, const L: usize>(
    value: Interleaved<T, V>,
    row: usize,
    start: usize,
) -> Interleaved<T, V> {
    // `unrolled` would become a slow library call.
    let roots: [Complex<T>; L] = from_fn(
        #[inline(always)]
        |i| scalar_twiddle::<N, INVERSE, T>(row * (start + i)),
    );
    let roots = load::<T, V, L>(&roots);
    let re = roots.pick(
        roots,
        #[inline(always)]
        |i| i & !1,
    );
    let im = roots.pick(
        roots,
        #[inline(always)]
        |i| i | 1,
    );
    value.product(re, im)
}

/// Slide the final tile back to keep a full register inside the matrix.
/// For H = 10 and L = 4 the tiles start at rows 0, 4 and 6.
const fn first_row(tile: usize, height: usize, samples: usize) -> usize {
    let row = tile * samples;
    if row + samples > height {
        height - samples
    } else {
        row
    }
}

/// Transforms the columns of an H x C matrix, transposes it, then transforms the rows.
///
/// A register holds L samples. The first pass handles GROUPS of L columns,
/// the second TILES of L rows. Moving the first butterfly into its own function changes
/// register allocation, even if it is inlined.
#[cfg_attr(not(debug_assertions), inline(always))]
fn apply<
    T: FftScalar,
    V: Vector<T>,
    const N: usize,
    const INVERSE: bool,
    const H: usize,
    const C: usize,
    const L: usize,
    const GROUPS: usize,
    const TILES: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    const {
        assert!(H * C == N && H >= L && C >= 2);
        assert!(GROUPS == C.div_ceil(L) && TILES == H.div_ceil(L));
    }
    // Put the partial group first. For C = 6 and L = 4, group 0 contributes
    // columns 0 and 1, then group 1 contributes columns 2 through 5.
    // After transposing, tiles[group][tile][lane] holds L rows of one column.
    let first_group = (C - 1) % L + 1;
    let tiles: [[[Interleaved<T, V>; L]; TILES]; GROUPS] = unrolled(
        #[inline(always)]
        |group| {
            let start = if group == 0 {
                0
            } else {
                first_group + L * (group - 1)
            };

            let bins: [_; H] = inlined_butterfly::<_, N, INVERSE, H, _>(
                #[inline(always)]
                |r| {
                    Interleaved::<T, V>::new(if (H - r) * C < L {
                        load_last_row::<T, V, L>(input, (H - r) * C)
                    } else {
                        load::<T, V, L>(&input[r * C + start..])
                    })
                },
            );
            let rotated: [_; H] = unrolled(
                #[inline(always)]
                |r| {
                    // A single leading column has only unity twiddles.
                    if r == 0 || (group == 0 && first_group == 1) {
                        bins[r]
                    } else {
                        twiddle::<T, V, N, INVERSE, L>(bins[r], r, start)
                    }
                },
            );

            unrolled(
                #[inline(always)]
                |tile| {
                    let row = first_row(tile, H, L);
                    let rows: [_; L] = unrolled(|i| rotated[row + i].0);
                    V::transpose_samples(rows).map(Interleaved::new)
                },
            )
        },
    );

    unrolled::<(), TILES>(
        #[inline(always)]
        |tile| {
            let row = first_row(tile, H, L);
            let bins: [_; C] = inlined_butterfly::<_, N, INVERSE, C, _>(
                #[inline(always)]
                |c| {
                    if c < first_group {
                        tiles[0][tile][c]
                    } else {
                        tiles[1 + (c - first_group) / L][tile][(c - first_group) % L]
                    }
                },
            );
            unrolled::<(), C>(
                #[inline(always)]
                |k| {
                    store::<T, V, L>(bins[k], &mut output[k * H + row..]);
                },
            );
        },
    );
}

#[cfg(all(test, target_arch = "x86_64", target_feature = "avx512f"))]
mod short_plans;
