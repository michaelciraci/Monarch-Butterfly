//! Selects and runs the two passes for any pair of butterflies.
use super::schedule::plan_radix;
#[cfg(target_arch = "x86_64")]
use super::short_first;
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
use super::tiled;
use super::{single, Row};
use crate::butterflies::{butterfly, unrolled};
use crate::with_const::with_const;
use crate::{Complex, FftScalar, SimdBackend};
use core::array::from_fn;

type Kernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N]);
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
type TryTiles<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N]) -> bool;

#[inline(always)]
fn load<T: FftScalar, const N: usize>(input: &[Complex<T>; N], offset: usize) -> Row<T> {
    Row(from_fn(|j| input[offset + j]))
}

// Keep each set of columns in its own frame in unoptimized builds.
#[cfg_attr(debug_assertions, inline)]
#[cfg_attr(not(debug_assertions), inline(always))]
fn columns<
    T: FftScalar,
    const N: usize,
    const INVERSE: bool,
    const HEIGHT: usize,
    const GROUPS: usize,
>(
    input: &[Complex<T>; N],
    width: usize,
    start: usize,
) -> [[Row<T>; 4]; GROUPS] {
    let bins = butterfly::<_, N, INVERSE, HEIGHT, _>(|i| load(input, i * width + start));
    unrolled(
        #[inline(always)]
        |group| {
            let base = 4 * group;
            // Padding repeats the last live bin and is discarded at the final store.
            let rows = unrolled(|lane| {
                let i = (base + lane).min(HEIGHT - 1);
                bins[i].twiddle::<N, INVERSE>(i, start).0
            });
            Row::transpose(rows)
        },
    )
}

#[cfg_attr(not(debug_assertions), inline(always))]
pub(super) fn apply<T: FftScalar, const N: usize, const INVERSE: bool, const RADER_INNER: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let kernel: Kernel<T, N> = const {
        #[cfg(target_arch = "x86_64")]
        let short = if RADER_INNER {
            None
        } else {
            short_first::select::<T, N, INVERSE>()
        };
        #[cfg(not(target_arch = "x86_64"))]
        let short: Option<Kernel<T, N>> = None;
        match (short, plan_radix(N, T::Simd::LANES, RADER_INNER)) {
            (Some(kernel), _) => kernel,
            (None, Some(height)) => {
                with_const!(height, H => plan::<T, N, INVERSE, RADER_INNER, H, { H.div_ceil(4) }>)
            }
            // The compiler also evaluates this for lengths that never get here.
            (None, None) => |_, _| unreachable!(),
        }
    };
    kernel(input, output)
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn plan<
    T: FftScalar,
    const N: usize,
    const INVERSE: bool,
    const RADER_INNER: bool,
    const HEIGHT: usize,
    const GROUPS: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    {
        let try_tiles: TryTiles<T, N> = const {
            with_const!(N / HEIGHT, W => tiled::try_transform::<T, N, INVERSE, HEIGHT, W>)
        };
        if try_tiles(input, output) {
            return;
        }
    }
    let kernel: Kernel<T, N> = const {
        if !single::preferred(N, T::Simd::LANES, RADER_INNER) {
            with_const!(N / HEIGHT, W => {
                compose::<T, N, INVERSE, HEIGHT, W, GROUPS, { W.div_ceil(4) }>
            })
        } else if RADER_INNER && crate::planner::sse2_rader_columns(N, T::Simd::LANES) {
            with_const!(N / HEIGHT, W => single::apply::<T, N, INVERSE, HEIGHT, W, true>)
        } else {
            with_const!(N / HEIGHT, W => single::apply::<T, N, INVERSE, HEIGHT, W, false>)
        }
    };
    kernel(input, output)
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

pub(super) const fn use_coprime(height: usize, width: usize, lanes: usize) -> bool {
    // With two or three rows and a coprime width, Good-Thomas replaces all the
    // twiddle products with permutations. Input n = WIDTH*a + HEIGHT*b mod N.
    // With the AVX backend and AVX-512 enabled, LLVM turns the strided
    // input permutation into expensive masked loads. Keep contiguous
    // columns on that target.
    let masked_loads = cfg!(target_feature = "avx512f");
    // For two rows, the permutation won on NEON only when a vector
    // holds one complex sample. Wider vectors favor contiguous loads.
    let prefer_permutation = match height {
        2 => lanes == 2,
        3 => !masked_loads,
        _ => false,
    };
    prefer_permutation && !width.is_multiple_of(height)
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn compose<
    T: FftScalar,
    const N: usize,
    const INVERSE: bool,
    const HEIGHT: usize,
    const WIDTH: usize,
    const GROUPS: usize,
    const TILES: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let finish = |columns: Columns<'_, T, WIDTH, GROUPS>| {
        butterfly::<_, N, INVERSE, WIDTH, _>(|i| columns.get(i))
    };
    const { assert!(WIDTH >= 4 && WIDTH <= 31) }
    let tiles: [_; TILES] = unrolled(
        #[inline(always)]
        |i| {
            let start = Columns::<T, WIDTH, GROUPS>::start(i);
            if const { use_coprime(HEIGHT, WIDTH, T::Simd::LANES) } {
                let row =
                    |a: usize| Row(from_fn(|b| input[(WIDTH * a + HEIGHT * (start + b)) % N]));
                let bins = butterfly::<_, N, INVERSE, HEIGHT, _>(row);
                let rows = unrolled(|i| bins[i.min(HEIGHT - 1)].0);
                [Row::transpose(rows); GROUPS]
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
        *output = *groups.as_flattened().first_chunk::<N>().unwrap();
        return;
    }
    *output = collect::<_, N, HEIGHT, WIDTH, GROUPS>(unrolled(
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
