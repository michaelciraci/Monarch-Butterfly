//! Two passes over an H×C matrix. One vector holds W independent columns.
//! Transpose complete W×W tiles between passes, including the right and
//! bottom edges. Overlap is safe because repeated columns are identical
//! and each pass reads a different buffer from the one it writes.
use super::{butterfly, Complex, FftRoots, FftScalar, Pack, SimdBackend};
use crate::factors::factorize;
use core::array::from_fn;
use core::mem::MaybeUninit;

#[cfg(feature = "planner-audit-composite")]
pub(crate) mod batch;
#[cfg(target_arch = "aarch64")]
mod neon;
#[cfg(feature = "planner-audit-power-block")]
pub(crate) mod power;
#[cfg(target_arch = "x86_64")]
mod x86;

pub(crate) trait Tile<T: FftScalar, const W: usize>: SimdBackend<T> {
    #[cfg(feature = "planner-audit-power-packed")]
    #[inline(always)]
    fn packed_product(x: [Complex<T>; 4], roots: [Complex<T>; 4]) -> [Complex<T>; 4] {
        crate::interleaved::Row(x).mul_roots(roots).0
    }

    fn split(x: &[Complex<T>; W]) -> (Self::Vector, Self::Vector);
    fn join(re: Self::Vector, im: Self::Vector, out: &mut [Complex<T>; W]);
    fn transpose(rows: [Self::Vector; W]) -> [Self::Vector; W];

    /// The sample held by each lane after `split_lanes`. AVX shuffles within
    /// 128-bit halves, so restoring the natural order takes extra shuffles.
    #[cfg(feature = "planner-audit-composite")]
    const ORDER: [usize; W] = {
        let mut order = [0; W];
        let mut i = 0;
        while i < W {
            order[i] = i;
            i += 1;
        }
        order
    };
    /// Like `split`, with lanes in `ORDER`.
    #[cfg(feature = "planner-audit-composite")]
    #[inline(always)]
    fn split_lanes(x: &[Complex<T>; W]) -> (Self::Vector, Self::Vector) {
        Self::split(x)
    }
    /// Like `join`, for lanes in `ORDER`.
    #[cfg(feature = "planner-audit-composite")]
    #[inline(always)]
    fn join_lanes(re: Self::Vector, im: Self::Vector, out: &mut [Complex<T>; W]) {
        Self::join(re, im, out);
    }
    /// Like `transpose`, for rows that are already in memory.
    #[cfg(feature = "planner-audit-composite")]
    #[inline(always)]
    fn transpose_from(rows: [&Self::Vector; W]) -> [Self::Vector; W] {
        Self::transpose(rows.map(|v| *v))
    }
}

/// Twiddles between two passes, borrowed from static memory. In code generic
/// over the scalar, `&const { TABLE }` is a temporary, and LLVM may copy the
/// whole table to the stack on every call. Implement this per scalar instead.
pub(crate) trait CrossRoots<const N: usize>: FftRoots<N> + 'static {
    /// Real and imaginary parts of w^(r * c).
    fn split_roots<const H: usize, const C: usize>() -> &'static SplitRoots<Self, H, C>;
    /// Interleaved w^(r * c) in rows of length C.
    #[cfg(feature = "planner-audit-strip")]
    fn row_roots<const C: usize>() -> &'static [Complex<Self>; N];
}

type SplitRoots<T, const H: usize, const C: usize> = ([[T; C]; H], [[T; C]; H]);

const fn split_roots<T: FftRoots<N>, const N: usize, const H: usize, const C: usize>(
) -> SplitRoots<T, H, C> {
    let mut re = [[T::ROOT_RE[0]; C]; H];
    let mut im = [[T::ROOT_IM[0]; C]; H];
    let mut r = 0;
    while r < H {
        let mut c = 0;
        while c < C {
            re[r][c] = T::ROOT_RE[(r * c) % N];
            im[r][c] = T::ROOT_IM[(r * c) % N];
            c += 1;
        }
        r += 1;
    }
    (re, im)
}

// Lay out complete rows of twiddles at compile time so a partial
// final tile can use the same contiguous load as an interior tile.
#[cfg(feature = "planner-audit-strip")]
const fn row_roots<T: FftRoots<N>, const N: usize, const C: usize>() -> [Complex<T>; N] {
    let mut table = [T::VALUES[0]; N];
    let mut i = 0;
    while i < N {
        table[i] = T::VALUES[(i / C) * (i % C)];
        i += 1;
    }
    table
}

macro_rules! cross_roots {
    ($t:ty) => {
        impl<const N: usize> CrossRoots<N> for $t {
            #[inline(always)]
            fn split_roots<const H: usize, const C: usize>() -> &'static SplitRoots<Self, H, C> {
                const { &split_roots::<$t, N, H, C>() }
            }
            #[cfg(feature = "planner-audit-strip")]
            #[inline(always)]
            fn row_roots<const C: usize>() -> &'static [Complex<Self>; N] {
                const { &row_roots::<$t, N, C>() }
            }
        }
    };
}
cross_roots!(f32);
cross_roots!(f64);

// Keep small squares and the x86 radix-2 square kernels interleaved.
// Each split input uses two registers. On NEON, allow a larger second
// butterfly when each transposed row fills at least two vectors. This
// pass loads split data directly and needs no twiddles or transpose.
const fn prefer_split(h: usize, c: usize, w: usize, narrow: bool) -> bool {
    if h == c && (h <= 4 || (h.is_power_of_two() && (cfg!(target_arch = "x86_64") || w == 2))) {
        return false;
    }
    // Narrow AVX tiles give up half the vector width. Large prime
    // butterflies also spill heavily, especially when the last tile
    // repeats at least half its lanes. Composite radices factor further.
    if narrow && w == 4 && crate::factors::is_prime(c) {
        let overlap = h.next_multiple_of(w) - h;
        let budget = if overlap >= w / 2 { 4 * w } else { 6 * w };
        return c <= budget;
    }
    if w > 2 {
        return true;
    }
    if h < 2 * w {
        // With a short transposed row, only split when the first pass
        // has enough work to amortize the transpose. Limit the second
        // pass to three vectors. NEON needs complete first-pass tiles.
        return h > w
            && c > 2 * w
            && c <= 3 * w
            && (narrow || (cfg!(target_arch = "aarch64") && c.is_multiple_of(w)));
    }
    let second_budget = if cfg!(target_arch = "aarch64") {
        32
    } else {
        16
    };
    2 * h <= 16 && 2 * c <= second_budget
}

// Work in vector operations. Charge each partial group as a whole
// butterfly, and a store/load pair for each input register over budget.
// These are relative costs, not predictions of cycles or actual spills.
const fn work(n: usize) -> usize {
    let registers = if cfg!(target_arch = "aarch64") {
        32
    } else {
        16
    };
    n * factorize(n).radix_sum() + 2 * (2 * n).saturating_sub(registers)
}

// Rank factors with complete tiles first. Allowing padding in this
// search could replace a good pair with a short first pass.
const fn unpadded_width(h: usize, c: usize, lanes: usize) -> Option<usize> {
    let narrow = cfg!(all(
        target_arch = "x86_64",
        target_feature = "avx",
        not(feature = "simd-audit-sse2")
    )) && (h < lanes || c < lanes);
    let w = if narrow { lanes / 2 } else { lanes };
    if h < w || c < w || !prefer_split(h, c, w, narrow) {
        return None;
    }
    Some(w)
}

// Refine the schedule only after the factor pair is fixed. A short
// transposed row can repeat bin zero, but input loads must fit in full.
pub(crate) const fn tile_width(h: usize, c: usize, lanes: usize) -> Option<usize> {
    // Shared factors rule out the cheap three-row coprime permutation.
    // Keep two-lane doubles on their existing schedule.
    if h == 3 && c >= lanes && lanes >= 4 && c.is_multiple_of(h) {
        return Some(lanes);
    }
    let width = unpadded_width(h, c, lanes);
    // AVX f32 can replace two four-lane groups with one padded group.
    // A four-row butterfly already fits a single narrow group.
    #[cfg(target_arch = "x86_64")]
    if lanes == 8 && h > lanes / 2 && h < lanes && c >= lanes && width.is_some() {
        return Some(lanes);
    }
    width
}

pub(crate) const fn estimate(h: usize, c: usize, lanes: usize, original: bool) -> usize {
    let Some(w) = unpadded_width(h, c, lanes) else {
        return usize::MAX;
    };
    let rows = h.div_ceil(w);
    let columns = c.div_ceil(w);
    let repeated = rows * columns * w * w - h * c;
    // Avoid a new layout if most lanes repeat work, or a small two-lane
    // rectangle would need an overlapping tile just to finish its edge.
    if !original && (repeated > h * c || (w == 2 && columns <= 3 && repeated != 0)) {
        return usize::MAX;
    }
    // On x86, overlapping tiles can keep first-pass bins live across
    // transposes. Budget a split tile alongside the bins, charging a
    // store/reload per excess register per column group. Approximate
    // repeated complex twiddles by four multiplies and two adds.
    let overlap_work = if cfg!(target_arch = "x86_64") && repeated != 0 {
        let excess = (2 * h + 2 * w).saturating_sub(16);
        2 * excess * columns + 6 * repeated / w
    } else {
        0
    };
    // Each tile shuffles both components through log2(w) stages. Account
    // separately for the two components of redundant intermediate stores.
    columns * work(h)
        + rows * work(c)
        + rows * columns * 2 * w * w.ilog2() as usize
        + 2 * repeated / w
        + overlap_work
}

#[inline(always)]
fn start<const D: usize, const W: usize>(g: usize) -> usize {
    (g * W).min(D.saturating_sub(W))
}

// With one padded row group and two overlapping AVX f32 tiles,
// expand the first pass so LLVM can discard redundant columns.
const fn trim_overlap(h: usize, c: usize, w: usize) -> bool {
    w == 8 && h < w && c > w && c < 2 * w
}

// Only the first tile's unique prefix is needed. Keep both loads full.
#[inline(always)]
fn first_tiles<const H: usize, const C: usize, const W: usize>(
    mut visit: impl FnMut(usize, core::ops::Range<usize>),
) {
    if trim_overlap(H, C, W) {
        visit(0, 0..C - W);
        visit(C - W, 0..W);
    } else {
        for g in 0..C.div_ceil(W) {
            visit(start::<C, W>(g), 0..W);
        }
    }
}

#[inline(always)]
pub(crate) fn transform<
    T: CrossRoots<N>,
    B: Tile<T, W>,
    const N: usize,
    const INVERSE: bool,
    const H: usize,
    const C: usize,
    const W: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    if const { H < W } {
        passes::<T, B, N, INVERSE, H, C, W, W, false>(input, output);
    } else {
        passes::<T, B, N, INVERSE, H, C, W, H, false>(input, output);
    }
}

#[inline(always)]
fn column_fft<
    T: FftRoots<N>,
    B: SimdBackend<T>,
    const N: usize,
    const INVERSE: bool,
    const D: usize,
    const POWER: bool,
    F: Fn(usize) -> Pack<T, B>,
>(
    bins: &mut [MaybeUninit<Pack<T, B>>; D],
    read: F,
) -> &[Pack<T, B>] {
    // Select before monomorphization. The small butterfly catalogue is bounded.
    let run = const {
        type Kernel<V, Reader, const LEN: usize> = fn(&mut [MaybeUninit<V>; LEN], Reader) -> &[V];
        let kernel: Kernel<Pack<T, B>, F, D> = match POWER {
            #[cfg(feature = "planner-audit-power-block")]
            true => |out, read| {
                power::columns::<T, _, N, INVERSE, D>(out, read, super::MixedValue::mul_root)
            },
            _ => |out, read| {
                out.write_copy_of_slice(&butterfly::<Pack<T, B>, N, INVERSE, D, F>(read))
            },
        };
        kernel
    };
    run(bins, read)
}

#[inline(always)]
fn passes<
    T: CrossRoots<N>,
    B: Tile<T, W>,
    const N: usize,
    const INVERSE: bool,
    const H: usize,
    const C: usize,
    const W: usize,
    const STRIDE: usize,
    const POWER: bool,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    assert_eq!(B::LANES, W);
    assert_eq!(H * C, N);
    let initial = if POWER {
        const {
            assert!(!POWER || (H == STRIDE && H.is_multiple_of(W) && C.is_multiple_of(W)));
        }
        MaybeUninit::uninit()
    } else {
        MaybeUninit::new(T::zero())
    };
    let mut re = [[initial; STRIDE]; C];
    let mut im = [[initial; STRIDE]; C];
    let (wr, wi) = T::split_roots::<H, C>();
    let load = |row: &[T], c: usize| {
        let lanes = row[c..].first_chunk::<W>().unwrap();
        // SAFETY: W equals the backend width and the whole chunk is initialized.
        unsafe { B::load(lanes.as_ptr()) }
    };
    // Reuse column storage across tiles. Returning long arrays by value
    // can leave a copy per column group even in optimized builds.
    let zero = Pack::<T, B> {
        re: B::splat(T::zero()),
        im: B::splat(T::zero()),
    };
    let slot = if POWER && cfg!(feature = "planner-audit-power-nozero") {
        MaybeUninit::uninit()
    } else {
        MaybeUninit::new(zero)
    };
    let mut storage = [slot; H];
    first_tiles::<H, C, W>(
        #[inline(always)]
        |c, columns| {
            let bins = column_fft::<T, B, N, INVERSE, H, POWER, _>(&mut storage, |r| {
                let (re, im) = B::split(input[r * C + c..].first_chunk().unwrap());
                Pack { re, im }
            });
            for h in 0..H.div_ceil(W) {
                let r = start::<H, W>(h);
                // Finish one tile before starting the next. Only its W products
                // must be available together for the register transpose.
                let product = |i: usize| {
                    // Duplicate the untwiddled bin in the unused lane.
                    let k = if H < W && i >= H { 0 } else { r + i };
                    let x = bins[k];
                    if k == 0 {
                        return x;
                    }
                    let a = load(&wr[k], c);
                    let b = load(&wi[k], c);
                    let neg_b = B::sub(B::splat(-T::zero()), b);
                    let (minus_sin, sin) = if INVERSE { (neg_b, b) } else { (b, neg_b) };
                    Pack::<T, B> {
                        re: B::mul_add(x.re, a, B::mul(x.im, minus_sin)),
                        im: B::mul_add(x.im, a, B::mul(x.re, sin)),
                    }
                };
                // Keep both tiles inline when expanding the loop.
                let tile: [_; W] = if trim_overlap(H, C, W) {
                    super::super::mixed::unrolled(product)
                } else {
                    from_fn(product)
                };
                let real = B::transpose(tile.map(|x| x.re));
                let imag = B::transpose(tile.map(|x| x.im));
                for j in columns.clone() {
                    let dst_re = re[c + j][r..].first_chunk_mut::<W>().unwrap();
                    let dst_im = im[c + j][r..].first_chunk_mut::<W>().unwrap();
                    // SAFETY: Each destination is a complete writable vector.
                    unsafe {
                        B::store(dst_re.as_mut_ptr().cast(), real[j]);
                        B::store(dst_im.as_mut_ptr().cast(), imag[j]);
                    }
                }
            }
        },
    );
    // SAFETY: Small plans initialize both matrices before the first pass.
    // Power plans have exact W-by-W tiles. first_tiles visits every column
    // group with lanes 0..W, and start visits every row group without
    // overlap or padding. The two stores above fill every element of both
    // matrices before this point. MaybeUninit<T> has the layout of T.
    let (re, im) = unsafe {
        (
            &*re.as_ptr().cast::<[[T; STRIDE]; C]>(),
            &*im.as_ptr().cast::<[[T; STRIDE]; C]>(),
        )
    };
    let mut storage = [slot; C];
    for g in 0..H.div_ceil(W) {
        let c = start::<H, W>(g);
        let bins = column_fft::<T, B, N, INVERSE, C, POWER, _>(&mut storage, |r| Pack {
            re: load(&re[r], c),
            im: load(&im[r], c),
        });
        for (r, x) in bins.iter().enumerate() {
            if H < W {
                let mut row = [Complex::new(T::zero(), T::zero()); W];
                B::join(x.re, x.im, &mut row);
                output[r * H..][..H].copy_from_slice(&row[..H]);
            } else {
                B::join(x.re, x.im, output[r * H + c..].first_chunk_mut().unwrap());
            }
        }
    }
}

// For H == W one transposed tile already holds complete second-pass
// inputs. Keep the pairs of vectors together up to the final join.
#[cfg(feature = "planner-audit-strip")]
#[inline(always)]
pub(crate) fn strip<
    T: CrossRoots<N>,
    B: Tile<T, W>,
    const N: usize,
    const INVERSE: bool,
    const C: usize,
    const W: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    const {
        assert!(B::LANES == W && N == C * W && C >= W);
    }
    let roots = T::row_roots::<C>();
    let zero = B::splat(T::zero());
    let mut columns = [Pack::<T, B> { re: zero, im: zero }; C];
    first_tiles::<W, C, W>(|c, live| {
        let bins = butterfly::<Pack<T, B>, N, INVERSE, W, _>(|r| {
            let (re, im) = B::split(input[r * C + c..].first_chunk().unwrap());
            Pack { re, im }
        });
        let tile: [_; W] = super::super::mixed::unrolled(|k| {
            let x = bins[k];
            if k == 0 {
                return x;
            }
            let (a, b) = B::split(roots[k * C + c..].first_chunk().unwrap());
            let neg_b = B::sub(B::splat(-T::zero()), b);
            let (minus_sin, sin) = if INVERSE { (neg_b, b) } else { (b, neg_b) };
            Pack::<T, B> {
                re: B::mul_add(x.re, a, B::mul(x.im, minus_sin)),
                im: B::mul_add(x.im, a, B::mul(x.re, sin)),
            }
        });
        let re = B::transpose(tile.map(|x| x.re));
        let im = B::transpose(tile.map(|x| x.im));
        for j in live {
            columns[c + j] = Pack {
                re: re[j],
                im: im[j],
            };
        }
    });
    let bins = butterfly::<Pack<T, B>, N, INVERSE, C, _>(|i| columns[i]);
    for (row, x) in output.as_chunks_mut::<W>().0.iter_mut().zip(bins) {
        B::join(x.re, x.im, row);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn two_lane_schedule_limits_each_pass() {
        for narrow in [false, true] {
            assert!(!prefer_split(2, 5, 2, narrow));
            assert!(!prefer_split(3, 4, 2, narrow));
            assert!(!prefer_split(3, 7, 2, narrow));
            assert_eq!(prefer_split(3, 5, 2, narrow), narrow);
            assert_eq!(
                prefer_split(3, 6, 2, narrow),
                narrow || cfg!(target_arch = "aarch64")
            );
        }
        assert!(prefer_split(5, 7, 2, false));
        assert!(!prefer_split(8, 8, 2, false));
        assert!(!prefer_split(3, 11, 2, false));
        assert!(!prefer_split(9, 11, 2, false));
        assert!(!prefer_split(8, 17, 2, false));
        for (h, c) in [(4, 9), (5, 11), (8, 16)] {
            assert_eq!(prefer_split(h, c, 2, false), cfg!(target_arch = "aarch64"));
        }
    }

    #[test]
    fn narrow_prime_budget_accounts_for_overlap() {
        assert!(prefer_split(4, 23, 4, true));
        assert!(!prefer_split(4, 29, 4, true));
        assert!(!prefer_split(6, 23, 4, true));
        assert!(prefer_split(7, 23, 4, true));
        assert!(prefer_split(6, 23, 4, false));
        assert!(prefer_split(7, 28, 4, true));
    }

    #[cfg(target_arch = "x86_64")]
    const _: () = {
        let single = <f32 as FftScalar>::Simd::LANES;
        let double = <f64 as FftScalar>::Simd::LANES;
        assert!(tile_width(3, 4, single).is_none());
        assert!(matches!(tile_width(3, 9, single), Some(w) if w == single));
        assert!(matches!(tile_width(3, 15, double), Some(4)) == (double == 4));
        assert!(matches!(tile_width(4, 9, single), Some(4)));
        assert!(matches!(tile_width(5, 7, single), Some(4)));
        assert!(matches!(tile_width(5, 11, single), Some(w) if w == single));
        assert!(matches!(tile_width(6, 9, single), Some(w) if w == single));
        assert!(matches!(tile_width(7, 18, single), Some(w) if w == single));
    };

    #[test]
    fn three_row_padding_requires_shared_radix() {
        let mut input = [Complex::new(0.0f32, 0.0); 27];
        input[0].re = 1.0;
        let mut output = [Complex::new(0.0, 0.0); 27];
        let used = f32::try_tiles::<false, 3, 9>(&input, &mut output);
        assert!(used);
        assert_eq!(output, [input[0]; 27]);

        let coprime = [Complex::new(0.0f32, 0.0); 15];
        assert!(!f32::try_tiles::<false, 3, 5>(
            &coprime,
            &mut [coprime[0]; 15]
        ));
        let double = [Complex::new(0.0f64, 0.0); 27];
        assert_eq!(
            f64::try_tiles::<false, 3, 9>(&double, &mut [double[0]; 27]),
            <f64 as FftScalar>::Simd::LANES == 4
        );
    }

    #[test]
    fn short_rectangles_use_four_lane_tiles() {
        let mut input = [Complex::new(0.0f32, 0.0); 35];
        input[0].re = 1.0;
        let mut output = [Complex::new(0.0, 0.0); 35];
        let used = f32::try_tiles::<false, 5, 7>(&input, &mut output);
        assert!(used);
        assert_eq!(output, [input[0]; 35]);
    }

    #[test]
    fn native_lane_order() {
        fn check<T: FftScalar + core::fmt::Debug, B: Tile<T, W>, const W: usize>() {
            assert_eq!(W, B::LANES);
            let value = |r: usize, c: usize| {
                let n = T::from_f64((1 + r * W + c) as f64);
                Complex::new(n, -n)
            };
            let rows: [_; W] = from_fn(|r| B::split(&from_fn(|c| value(r, c))));
            let re = B::transpose(rows.map(|x| x.0));
            let im = B::transpose(rows.map(|x| x.1));
            for c in 0..W {
                let mut out = [Complex::new(T::zero(), T::zero()); W];
                B::join(re[c], im[c], &mut out);
                assert_eq!(out, from_fn(|r| value(r, c)));
            }
            #[cfg(feature = "planner-audit-composite")]
            {
                // Transposing native-order rows restores the natural order.
                let rows: [_; W] = from_fn(|r| B::split_lanes(&from_fn(|c| value(r, c))));
                let re = B::transpose_from(from_fn(|r| &rows[B::ORDER[r]].0));
                let im = B::transpose_from(from_fn(|r| &rows[B::ORDER[r]].1));
                for lane in 0..W {
                    let mut out = [Complex::new(T::zero(), T::zero()); W];
                    B::join_lanes(re[lane], im[lane], &mut out);
                    assert_eq!(out, from_fn(|r| value(r, B::ORDER[lane])));
                }
            }
        }
        #[cfg(all(
            target_arch = "x86_64",
            target_feature = "avx",
            not(feature = "simd-audit-sse2")
        ))]
        check::<f32, crate::simd::sse2::F32, 4>();
        check::<f32, <f32 as FftScalar>::Simd, { <f32 as FftScalar>::Simd::LANES }>();
        check::<f64, <f64 as FftScalar>::Simd, { <f64 as FftScalar>::Simd::LANES }>();
    }

    #[test]
    fn first_pass_writes_every_column() {
        fn check<const H: usize, const C: usize>(trim: bool) {
            let mut visits = [0; C];
            first_tiles::<H, C, 8>(|offset, lanes| {
                assert!(offset + 8 <= C && lanes.end <= 8);
                for lane in lanes {
                    visits[offset + lane] += 1;
                }
            });
            assert!(visits.iter().all(|&n| n > 0));
            let expected = if trim { C } else { C.next_multiple_of(8) };
            assert_eq!(visits.iter().sum::<usize>(), expected);
        }
        check::<5, 8>(false);
        check::<3, 9>(true);
        check::<5, 10>(true);
        check::<7, 11>(true);
        check::<6, 12>(true);
        check::<5, 13>(true);
        check::<7, 14>(true);
        check::<3, 15>(true);
        check::<6, 16>(false);
        check::<7, 17>(false);
        check::<8, 9>(false);
        check::<9, 11>(false);
    }

    #[test]
    fn overlap_covers_each_column_without_crossing_row_boundaries() {
        fn check<const D: usize, const W: usize>() {
            let mut seen = [false; D];
            for i in 0..D.div_ceil(W) {
                let c = start::<D, W>(i);
                seen[c..c + W].fill(true);
            }
            assert!(seen.into_iter().all(|x| x));
        }
        check::<5, 2>();
        check::<7, 4>();
        check::<8, 8>();
        check::<13, 8>();
    }
}
