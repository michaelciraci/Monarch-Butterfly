//! The two passes, with one full register of samples per value.
use super::schedule::height;
use crate::butterflies::{inlined_butterfly, unrolled};
use crate::planner::Kernel;
use crate::roots::scalar_twiddle;
use crate::simd::interleaved::{Interleaved, load, store};
use crate::with_const::with_const;
use crate::{Complex, FftScalar, Vector};
use core::array::from_fn;

/// Select the arithmetic and matrix dimensions at compile time. A register
/// holds L complex samples. Stable Rust cannot use H.div_ceil(L) as an
/// array length when H and L are generic. Bind H and C one at a time
/// using `with_const!` and use the literal register width in each arm.
pub(super) const fn kernel<T: FftScalar, const N: usize, const INVERSE: bool>() -> Kernel<T, N> {
    if crate::tuning::fuse_two_pass::<T>(N) {
        with_height::<T, N, INVERSE, true>()
    } else {
        with_height::<T, N, INVERSE, false>()
    }
}

const fn with_height<T: FftScalar, const N: usize, const INVERSE: bool, const FUSED: bool>()
-> Kernel<T, N> {
    let samples = T::Simd::LANES / 2;
    let rows = height(N, samples).expect("a length with two butterflies");
    with_const!(const H = rows; match samples {
        1 => with_width::<T, N, INVERSE, H, 1, H, FUSED>(),
        2 => with_width::<T, N, INVERSE, H, 2, { H.div_ceil(2) }, FUSED>(),
        4 => with_width::<T, N, INVERSE, H, 4, { H.div_ceil(4) }, FUSED>(),
        _ => panic!("unexpected vector width"),
    })
}

const fn with_width<
    T: FftScalar,
    const N: usize,
    const INVERSE: bool,
    const H: usize,
    const L: usize,
    const TILES: usize,
    const FUSED: bool,
>() -> Kernel<T, N> {
    with_const!(const C = N / H; match L {
        1 => apply::<T, N, INVERSE, H, C, L, C, TILES, FUSED>,
        2 => apply::<T, N, INVERSE, H, C, L, { C.div_ceil(2) }, TILES, FUSED>,
        4 => apply::<T, N, INVERSE, H, C, L, { C.div_ceil(4) }, TILES, FUSED>,
        _ => panic!("unexpected vector width"),
    })
}

/// Earlier rows can load past their end into the next row. For a short final
/// row, read the last full register and move the C live samples to the front.
/// Keeping C constant lets AVX use a fixed shuffle.
#[inline(always)]
fn load_last_row<T: FftScalar, const L: usize, const C: usize>(input: &[Complex<T>]) -> T::Simd {
    let end = load::<T, L>(&input[input.len() - L..]);
    end.pick(
        end,
        #[inline(always)]
        |i| (i + 2 * (L - C)) % (2 * L),
    )
}

/// Multiplies row `row` of the L columns from `start` on by their twiddles.
#[inline(always)]
fn twiddle<T: FftScalar, const N: usize, const INVERSE: bool, const L: usize, const FUSED: bool>(
    value: Interleaved<T, FUSED>,
    row: usize,
    start: usize,
) -> Interleaved<T, FUSED> {
    // `unrolled` would become a slow library call.
    let roots: [Complex<T>; L] = from_fn(
        #[inline(always)]
        |i| scalar_twiddle::<N, INVERSE, T>(row * (start + i)),
    );
    let roots = load::<T, L>(&roots);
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
    if height >= samples && row + samples > height {
        height - samples
    } else {
        row
    }
}

/// Transforms the columns of an H x C matrix, transposes it, then transforms the rows.
///
/// A register holds L samples. The first pass handles GROUPS of L columns,
/// the second TILES of L rows. Keep the two unrolled loops together here.
/// Extracting the first butterfly into a separate function changes register
/// allocation even when LLVM inlines it.
#[cfg_attr(not(debug_assertions), inline(always))]
fn apply<
    T: FftScalar,
    const N: usize,
    const INVERSE: bool,
    const H: usize,
    const C: usize,
    const L: usize,
    const GROUPS: usize,
    const TILES: usize,
    const FUSED: bool,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    const {
        assert!(H * C == N && H >= 2 && C >= 2 && N >= L);
        assert!(GROUPS == C.div_ceil(L) && TILES == H.div_ceil(L));
    }
    // Put the partial group first. For C = 6 and L = 4, group 0 contributes
    // columns 0 and 1, then group 1 contributes columns 2 through 5.
    // After transposing, tiles[group][tile][lane] holds L rows of one column.
    let first_group = (C - 1) % L + 1;
    let in_output = const { crate::tuning::reuse_output(H, C, L) };
    let tiles: [[[Interleaved<T, FUSED>; L]; TILES]; GROUPS] = unrolled(
        #[inline(always)]
        |group| {
            let start = if group == 0 {
                0
            } else {
                first_group + L * (group - 1)
            };

            // Transform L columns, then rotate the bins for the second pass.
            let bins: [_; H] = inlined_butterfly::<_, N, INVERSE, H, _>(
                #[inline(always)]
                |r| {
                    Interleaved::<T, FUSED>(if C < L && r == H - 1 {
                        load_last_row::<T, L, C>(input)
                    } else {
                        load::<T, L>(&input[r * C + start..])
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
                        twiddle::<T, N, INVERSE, L, FUSED>(bins[r], r, start)
                    }
                },
            );

            // Transpose each L × L tile so the next pass can read whole rows.
            unrolled(
                #[inline(always)]
                |tile| {
                    let row = first_row(tile, H, L);
                    let rows: [_; L] = unrolled(|i| rotated[(row + i).min(H - 1)].0);
                    let columns = T::Simd::transpose_samples(rows).map(Interleaved);
                    if in_output {
                        let live = if group == 0 { first_group } else { L };
                        for (i, &column) in columns.iter().take(live).enumerate() {
                            store::<T, L, FUSED>(column, &mut output[(start + i) * H + row..]);
                        }
                    }
                    columns
                },
            )
        },
    );

    // Each lane now runs one length-C FFT. Read every column before
    // overwriting the tile when the output doubles as temporary storage.
    unrolled::<(), TILES>(
        #[inline(always)]
        |tile| {
            let row = first_row(tile, H, L);
            let bins: [_; C] = inlined_butterfly::<_, N, INVERSE, C, _>(
                #[inline(always)]
                |c| {
                    if in_output {
                        Interleaved(load::<T, L>(&output[c * H + row..]))
                    } else if c < first_group {
                        tiles[0][tile][c]
                    } else {
                        tiles[1 + (c - first_group) / L][tile][(c - first_group) % L]
                    }
                },
            );
            unrolled::<(), C>(
                #[inline(always)]
                |k| {
                    if H < L && k == C - 1 {
                        let mut last = [Complex::new(T::zero(), T::zero()); L];
                        store::<T, L, FUSED>(bins[k], &mut last);
                        output[k * H..].copy_from_slice(&last[..H]);
                    } else {
                        // Short rows run into the next one, which is written later.
                        store::<T, L, FUSED>(bins[k], &mut output[k * H + row..]);
                    }
                },
            );
        },
    );
}
