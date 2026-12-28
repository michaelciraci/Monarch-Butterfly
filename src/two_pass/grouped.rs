//! The two passes, with one full register of samples per value.
use super::schedule::height;
use crate::butterflies::{inlined_butterfly, unrolled};
use crate::planner::Kernel;
use crate::roots::scalar_twiddle;
use crate::simd::interleaved::{Interleaved, load, store};
use crate::with_const::with_const;
use crate::{Complex, FftScalar, Vector};
use core::array::from_fn;

// The literal widths are there because stable Rust rejects `HEIGHT.div_ceil(SAMPLES)` for a generic SAMPLES.
pub(super) const fn kernel<T: FftScalar, V: Vector<T>, const N: usize, const INVERSE: bool>()
-> Kernel<T, N> {
    let samples = V::LANES / 2;
    let rows = height(N, samples).expect("a length with two butterflies");
    with_const!(const HEIGHT = rows; match samples {
        1 => with_width::<T, V, N, INVERSE, HEIGHT, 1, HEIGHT>(),
        2 => with_width::<T, V, N, INVERSE, HEIGHT, 2, { HEIGHT.div_ceil(2) }>(),
        4 => with_width::<T, V, N, INVERSE, HEIGHT, 4, { HEIGHT.div_ceil(4) }>(),
        8 => with_width::<T, V, N, INVERSE, HEIGHT, 8, { HEIGHT.div_ceil(8) }>(),
        _ => panic!("unexpected vector width"),
    })
}

const fn with_width<
    T: FftScalar,
    V: Vector<T>,
    const N: usize,
    const INVERSE: bool,
    const HEIGHT: usize,
    const SAMPLES: usize,
    const TILES: usize,
>() -> Kernel<T, N> {
    with_const!(const WIDTH = N / HEIGHT; match SAMPLES {
        1 => transform::<T, V, N, INVERSE, HEIGHT, WIDTH, SAMPLES, WIDTH, TILES>,
        2 => transform::<T, V, N, INVERSE, HEIGHT, WIDTH, SAMPLES, { WIDTH.div_ceil(2) }, TILES>,
        4 => transform::<T, V, N, INVERSE, HEIGHT, WIDTH, SAMPLES, { WIDTH.div_ceil(4) }, TILES>,
        8 => transform::<T, V, N, INVERSE, HEIGHT, WIDTH, SAMPLES, { WIDTH.div_ceil(8) }, TILES>,
        _ => panic!("unexpected vector width"),
    })
}

/// Earlier rows can load past their end into the next row. For any row too
/// close to the end, shuffle from the last full register instead.
#[inline(always)]
fn load_last_row<T: FftScalar, V: Vector<T>, const SAMPLES: usize>(
    input: &[Complex<T>],
    remaining: usize,
) -> V {
    let end = load::<T, V, SAMPLES>(&input[input.len() - SAMPLES..]);
    end.pick(
        end,
        #[inline(always)]
        |i| (i + 2 * (SAMPLES - remaining)) % (2 * SAMPLES),
    )
}

/// Multiplies row `row` of the SAMPLES columns from `start` on by their twiddles.
#[inline(always)]
fn twiddle<
    T: FftScalar,
    V: Vector<T>,
    const N: usize,
    const INVERSE: bool,
    const SAMPLES: usize,
>(
    value: Interleaved<T, V>,
    row: usize,
    start: usize,
) -> Interleaved<T, V> {
    // `unrolled` would become a slow library call.
    let roots: [Complex<T>; SAMPLES] = from_fn(
        #[inline(always)]
        |i| scalar_twiddle::<N, INVERSE, T>(row * (start + i)),
    );
    let roots = load::<T, V, SAMPLES>(&roots);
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
/// For HEIGHT = 10 and SAMPLES = 4 the tiles start at rows 0, 4 and 6.
const fn first_row(tile: usize, height: usize, samples: usize) -> usize {
    let row = tile * samples;
    if row + samples > height {
        height - samples
    } else {
        row
    }
}

/// Transforms the columns of a HEIGHT x WIDTH matrix, transposes it, then transforms
/// the rows.
///
/// A register holds SAMPLES samples. The first pass handles GROUPS of SAMPLES columns,
/// the second TILES of SAMPLES rows. Moving the first butterfly into its own function
/// changes register allocation, even if it is inlined.
#[cfg_attr(not(debug_assertions), inline(always))]
fn transform<
    T: FftScalar,
    V: Vector<T>,
    const N: usize,
    const INVERSE: bool,
    const HEIGHT: usize,
    const WIDTH: usize,
    const SAMPLES: usize,
    const GROUPS: usize,
    const TILES: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    const {
        assert!(HEIGHT * WIDTH == N && HEIGHT >= SAMPLES && WIDTH >= 2);
        assert!(GROUPS == WIDTH.div_ceil(SAMPLES) && TILES == HEIGHT.div_ceil(SAMPLES));
    }
    // Put the partial group first. For WIDTH = 6 and SAMPLES = 4, group 0 holds
    // columns 0 and 1, and group 1 holds columns 2 through 5.
    let first_group = (WIDTH - 1) % SAMPLES + 1;
    // After transposing, tiles[group][tile][lane] holds SAMPLES rows of one column.
    let tiles: [[[Interleaved<T, V>; SAMPLES]; TILES]; GROUPS] = unrolled(
        #[inline(always)]
        |group| {
            let first_column = if group == 0 {
                0
            } else {
                first_group + SAMPLES * (group - 1)
            };

            let bins: [_; HEIGHT] = inlined_butterfly::<_, N, INVERSE, HEIGHT, _>(
                #[inline(always)]
                |r| {
                    Interleaved::<T, V>::new(if (HEIGHT - r) * WIDTH < SAMPLES {
                        load_last_row::<T, V, SAMPLES>(input, (HEIGHT - r) * WIDTH)
                    } else {
                        load::<T, V, SAMPLES>(&input[r * WIDTH + first_column..])
                    })
                },
            );
            let rotated: [_; HEIGHT] = unrolled(
                #[inline(always)]
                |r| {
                    // A single leading column has only unity twiddles.
                    if r == 0 || (group == 0 && first_group == 1) {
                        bins[r]
                    } else {
                        twiddle::<T, V, N, INVERSE, SAMPLES>(bins[r], r, first_column)
                    }
                },
            );

            unrolled(
                #[inline(always)]
                |tile| {
                    let row = first_row(tile, HEIGHT, SAMPLES);
                    let rows: [_; SAMPLES] = unrolled(|i| rotated[row + i].0);
                    V::transpose_samples(rows).map(Interleaved::new)
                },
            )
        },
    );

    unrolled::<(), TILES>(
        #[inline(always)]
        |tile| {
            let row = first_row(tile, HEIGHT, SAMPLES);
            let bins: [_; WIDTH] = inlined_butterfly::<_, N, INVERSE, WIDTH, _>(
                #[inline(always)]
                |c| {
                    if c < first_group {
                        tiles[0][tile][c]
                    } else {
                        let c = c - first_group;
                        tiles[1 + c / SAMPLES][tile][c % SAMPLES]
                    }
                },
            );
            unrolled::<(), WIDTH>(
                #[inline(always)]
                |k| {
                    store::<T, V, SAMPLES>(bins[k], &mut output[k * HEIGHT + row..]);
                },
            );
        },
    );
}
