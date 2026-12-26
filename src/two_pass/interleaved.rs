//! The two passes, with one register of interleaved samples per value.
//!
//! Loads and stores always move full registers. That allows any number of rows
//! and columns from two up, and keeps few values live at once.
use super::schedule::{allow_pair, radix};
use crate::butterflies::{has_butterfly, inlined_butterfly, unrolled, RADICES};
use crate::planner::Kernel;
use crate::roots::scalar_twiddle;
use crate::simd::Interleaved;
use crate::with_const::with_const;
use crate::{Complex, FftScalar, SimdBackend};
use core::array::from_fn;

/// Rows of the matrix, for registers of `samples`.
pub(super) const fn height(n: usize, samples: usize) -> Option<usize> {
    // Tiles of one sample are never partial, so the smaller butterfly can go first.
    if samples == 1 {
        return radix(n);
    }
    if let Some(h) = crate::planner::avx_rows(n, samples) {
        return Some(h);
    }
    // Four columns leave the second pass almost free.
    if n >= 16 && n <= 80 && n.is_multiple_of(4) && has_butterfly(n / 4) {
        return Some(n / 4);
    }
    // Otherwise the closest pair, with the longer butterfly first.
    let mut i = 0;
    while i < RADICES.len() {
        let h = RADICES[i];
        let c = n / h;
        if n.is_multiple_of(h) && h >= c && c >= 2 && has_butterfly(c) && allow_pair(h, c) {
            // The 25-point butterfly is slow with twiddles behind it.
            return Some(if h == 25 { c } else { h });
        }
        i += 1;
    }
    None
}

/// Whether butterflies fold signs and scales into fused multiply-adds. That needs
/// more registers. On AVX, f64 has too few of them. On NEON it gained up to 11%
/// while the matrix is short, and lost as much at f64 96 and f32 192.
const fn fused<T: FftScalar>(n: usize) -> bool {
    if cfg!(target_arch = "aarch64") {
        n * size_of::<Complex<T>>() <= 1024
    } else {
        T::Simd::LANES == 8
    }
}

pub(super) const fn kernel<T: FftScalar, const N: usize, const INVERSE: bool>() -> Kernel<T, N> {
    if fused::<T>(N) {
        rows::<T, N, INVERSE, true>()
    } else {
        rows::<T, N, INVERSE, false>()
    }
}

const fn rows<T: FftScalar, const N: usize, const INVERSE: bool, const FUSED: bool>() -> Kernel<T, N>
{
    let samples = T::Simd::LANES / 2;
    let height = height(N, samples).expect("a length with two butterflies");
    match samples {
        1 => with_const!(height, H => columns::<T, N, INVERSE, H, 1, H, FUSED>()),
        2 => with_const!(height, H => columns::<T, N, INVERSE, H, 2, { H.div_ceil(2) }, FUSED>()),
        4 => with_const!(height, H => columns::<T, N, INVERSE, H, 4, { H.div_ceil(4) }, FUSED>()),
        _ => panic!("unexpected vector width"),
    }
}

const fn columns<
    T: FftScalar,
    const N: usize,
    const INVERSE: bool,
    const H: usize,
    const L: usize,
    const TILES: usize,
    const FUSED: bool,
>() -> Kernel<T, N> {
    match L {
        1 => with_const!(N / H, C => apply::<T, N, INVERSE, H, C, L, C, TILES, FUSED>),
        2 => with_const!(N / H, C => {
            apply::<T, N, INVERSE, H, C, L, { C.div_ceil(2) }, TILES, FUSED>
        }),
        _ => with_const!(N / H, C => {
            apply::<T, N, INVERSE, H, C, L, { C.div_ceil(4) }, TILES, FUSED>
        }),
    }
}

/// Reads the first samples of `x` into a register.
#[inline(always)]
fn load<T: FftScalar, const L: usize>(x: &[Complex<T>]) -> T::Simd {
    const { assert!(T::Simd::LANES == 2 * L) }
    let x: &[_; L] = x.first_chunk().unwrap();
    // SAFETY: The array of repr(C) pairs fills one register.
    unsafe { T::Simd::load(x.as_ptr().cast()) }
}

#[inline(always)]
fn store<T: FftScalar, const L: usize, const FUSED: bool>(
    value: Interleaved<T, FUSED>,
    out: &mut [Complex<T>],
) {
    const { assert!(T::Simd::LANES == 2 * L) }
    let out: &mut [_; L] = out.first_chunk_mut().unwrap();
    // SAFETY: As above.
    unsafe { T::Simd::store(out.as_mut_ptr().cast(), value.0) }
}

/// First row of a tile. The last tile overlaps the one before it.
const fn first_row(tile: usize, height: usize, samples: usize) -> usize {
    let row = tile * samples;
    if height >= samples && row + samples > height {
        height - samples
    } else {
        row
    }
}

/// Whether the output holds the matrix between the passes.
///
/// Only with FMA, long f64 transforms gained, by up to 18%. Tiles must not
/// overlap, since each is overwritten by its results. Second passes of 11, 13 and
/// 14 points took longer, 14 up to three times.
const fn in_output(height: usize, columns: usize, samples: usize) -> bool {
    crate::simd::USE_FMA
        && samples == 2
        && height * columns > 128
        && height.is_multiple_of(samples)
        && columns <= 12
        && columns != 11
}

/// H rows and C columns, in GROUPS registers of L columns and TILES of L rows.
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
    // Only the first group can be partial. Its spare lanes hold samples of the
    // next row and are dropped after the transpose.
    let head = (C - 1) % L + 1;
    let in_output = const { in_output(H, C, L) };
    let tiles: [[[Interleaved<T, FUSED>; L]; TILES]; GROUPS] = unrolled(
        #[inline(always)]
        |group| {
            let start = if group == 0 {
                0
            } else {
                head + L * (group - 1)
            };
            let bins: [_; H] = inlined_butterfly::<_, N, INVERSE, H, _>(
                #[inline(always)]
                |r| {
                    if C < L && r == H - 1 {
                        // No row follows this one, so read back from its end.
                        let end = load::<T, L>(&input[N - L..]);
                        return Interleaved::<T, FUSED>(end.pick(
                            end,
                            #[inline(always)]
                            |i| (i + 2 * (L - C)) % (2 * L),
                        ));
                    }
                    Interleaved(load::<T, L>(&input[r * C + start..]))
                },
            );
            let bins: [_; H] = unrolled(
                #[inline(always)]
                |r| {
                    // A single leading column has only unity twiddles.
                    if r == 0 || (group == 0 && head == 1) {
                        return bins[r];
                    }
                    // `unrolled` starts from an array of equal values, which LLVM
                    // can fill with a slow library call.
                    let roots: [Complex<T>; L] = from_fn(
                        #[inline(always)]
                        |i| scalar_twiddle::<N, INVERSE, T>(r * (start + i)),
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
                    bins[r].product(re, im)
                },
            );
            unrolled(
                #[inline(always)]
                |tile| {
                    let row = first_row(tile, H, L);
                    let rows: [_; L] = unrolled(|i| bins[(row + i).min(H - 1)].0);
                    let columns = T::Simd::transpose_samples(rows).map(Interleaved);
                    if in_output {
                        let live = if group == 0 { head } else { L };
                        for (i, &column) in columns.iter().take(live).enumerate() {
                            store::<T, L, FUSED>(column, &mut output[(start + i) * H + row..]);
                        }
                    }
                    columns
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
                    if in_output {
                        // This tile is only overwritten after all its loads.
                        Interleaved(load::<T, L>(&output[c * H + row..]))
                    } else if c < head {
                        tiles[0][tile][c]
                    } else {
                        tiles[1 + (c - head) / L][tile][(c - head) % L]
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
                        // Rows shorter than a register run into the next one,
                        // which is written afterwards.
                        store::<T, L, FUSED>(bins[k], &mut output[k * H + row..]);
                    }
                },
            );
        },
    );
}

#[test]
fn every_two_pass_length_has_a_shape() {
    for n in 1..=crate::MAX_LEN {
        for samples in [1, 2, 4] {
            let Some(h) = height(n, samples) else {
                assert!(radix(n).is_none(), "{n}");
                continue;
            };
            assert!(n.is_multiple_of(h) && has_butterfly(h) && has_butterfly(n / h));
        }
    }
}
