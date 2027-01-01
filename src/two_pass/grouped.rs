//! The two passes, with one full register of samples per value.
use super::schedule::height;
use crate::butterflies::{Butterfly, unrolled};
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
        1 => transform::<T, V, N, INVERSE, HEIGHT, WIDTH, 1, WIDTH, 1, TILES>,
        2 => transform::<
            T, V, N, INVERSE, HEIGHT, WIDTH, 2,
            { WIDTH.div_ceil(2) }, { (WIDTH - 1) % 2 + 1 }, TILES,
        >,
        4 => transform::<
            T, V, N, INVERSE, HEIGHT, WIDTH, 4,
            { WIDTH.div_ceil(4) }, { (WIDTH - 1) % 4 + 1 }, TILES,
        >,
        8 => transform::<
            T, V, N, INVERSE, HEIGHT, WIDTH, 8,
            { WIDTH.div_ceil(8) }, { (WIDTH - 1) % 8 + 1 }, TILES,
        >,
        _ => panic!("unexpected vector width"),
    })
}

/// Loads the samples from `start` on. If they reach past the end, the lanes there are
/// unused, and the others come from the last full register.
#[inline(always)]
fn load_from<
    T: FftScalar,
    V: Vector<T>,
    const SAMPLES: usize,
    const N: usize,
    const WIDTH: usize,
>(
    input: &[Complex<T>; N],
    start: usize,
) -> Interleaved<T, V> {
    let last = N - SAMPLES;
    // The partial group comes first, so only rows narrower than a register can overrun.
    if WIDTH >= SAMPLES || start <= last {
        Interleaved::new(load::<T, V, SAMPLES>(&input[start..]))
    } else {
        let end = load::<T, V, SAMPLES>(&input[last..]);
        Interleaved::new(end.pick(
            end,
            #[inline(always)]
            |i| (i + 2 * (start - last)) % (2 * SAMPLES),
        ))
    }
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
    const FIRST_GROUP: usize,
    const TILES: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    const {
        assert!(HEIGHT * WIDTH == N);
        assert!(HEIGHT >= SAMPLES);
        assert!(WIDTH >= 2);
        assert!(GROUPS == WIDTH.div_ceil(SAMPLES));
        // The partial group comes first. For WIDTH = 6 and SAMPLES = 4,
        // group 0 holds columns 0 and 1, and group 1 holds columns 2 through 5.
        assert!(FIRST_GROUP + (GROUPS - 1) * SAMPLES == WIDTH);
        assert!(TILES == HEIGHT.div_ceil(SAMPLES));
    }

    // Transform the columns. tiles[group][tile][lane] holds SAMPLES rows of one column.
    let tiles: [[[Interleaved<T, V>; SAMPLES]; TILES]; GROUPS] = unrolled(
        #[inline(always)]
        |group| {
            let first_column = if FIRST_GROUP == SAMPLES {
                group * SAMPLES
            } else if group == 0 {
                0
            } else {
                FIRST_GROUP + SAMPLES * (group - 1)
            };
            let bins = Butterfly::<_, N, INVERSE>::run::<HEIGHT>(unrolled(
                #[inline(always)]
                |row| load_from::<T, V, SAMPLES, N, WIDTH>(input, row * WIDTH + first_column),
            ));
            let rows: [_; HEIGHT] = unrolled(
                #[inline(always)]
                |row| {
                    // A single leading column has only unity twiddles.
                    if row == 0 || (group == 0 && FIRST_GROUP == 1) {
                        bins[row]
                    } else {
                        twiddle::<T, V, N, INVERSE, SAMPLES>(bins[row], row, first_column)
                    }
                },
            );
            // Transpose so each lane follows a row instead of a column.
            unrolled(
                #[inline(always)]
                |tile| {
                    let first = first_row(tile, HEIGHT, SAMPLES);
                    V::transpose_samples(unrolled(|i| rows[first + i].0)).map(Interleaved::new)
                },
            )
        },
    );

    // Transform the rows.
    unrolled::<(), TILES>(
        #[inline(always)]
        |tile| {
            let bins = Butterfly::<_, N, INVERSE>::run::<WIDTH>(unrolled(
                #[inline(always)]
                |column| {
                    if FIRST_GROUP == SAMPLES {
                        tiles[column / SAMPLES][tile][column % SAMPLES]
                    } else if column < FIRST_GROUP {
                        tiles[0][tile][column]
                    } else {
                        let rest = column - FIRST_GROUP;
                        tiles[1 + rest / SAMPLES][tile][rest % SAMPLES]
                    }
                },
            ));
            let row = first_row(tile, HEIGHT, SAMPLES);
            unrolled::<(), WIDTH>(
                #[inline(always)]
                |bin| store::<T, V, SAMPLES>(bins[bin], &mut output[bin * HEIGHT + row..]),
            );
        },
    );
}
