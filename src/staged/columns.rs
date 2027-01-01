//! The passes for targets without kernels: scalar butterflies on adjacent columns.
//!
//! LLVM vectorizes a loop over columns if it holds the whole butterfly and has a
//! constant length. Between passes, every `CHUNK` samples can keep their real parts
//! before their imaginary parts, so that vectors load and store without shuffles.
use super::radix::{Port, Radix};
use crate::simd::{ScalarBackend, Split, parts, parts_mut};
use crate::{Complex, FftScalar};
use core::cell::Cell;
use core::mem::MaybeUninit;

/// Columns in the longest loop, and samples in a split chunk.
pub(super) const CHUNK: usize = 8;
const HALF: usize = 4;

/// Write the twiddles of one pass as `Join` reads them: for each loop, the cosines and
/// then the sines of every row.
pub(super) const fn write_twiddles<T: FftScalar>(
    out: &mut [Complex<T>],
    roots: &[Complex<T>],
    len: usize,
    radix: usize,
    step: usize,
    split: bool,
) {
    let out = parts_mut(out);
    let (mut at, mut column) = (0, 0);
    while column < len {
        let lanes = loop_width(len - column, radix, split);
        let mut r = 1;
        while r < radix {
            let mut lane = 0;
            while lane < lanes {
                let root = roots[(column + lane) * r * step];
                out[at + lane] = root.re;
                out[at + lanes + lane] = root.im;
                lane += 1;
            }
            at += 2 * lanes;
            r += 1;
        }
        column += lanes;
    }
}

/// Transform every column of `input` into the block that starts at its entry in `blocks`.
#[inline(always)]
pub(super) fn first_pass<T: FftScalar, const R: usize, const INVERSE: bool, const N: usize>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
    blocks: &[u32],
) {
    let columns = N / R;
    let split = columns > 1 && R.is_multiple_of(CHUNK);
    let mut first = First::<T, R, INVERSE, N> {
        input,
        output,
        blocks,
        split,
    };
    first.run_all::<R>(columns, split);
}

/// The same for samples that are already in block order, always forward.
#[inline(always)]
pub(super) fn first_pass_in_place<T: FftScalar, const R: usize>(data: &mut [Complex<T>]) {
    let split = data.len() > R && R.is_multiple_of(CHUNK);
    for block in data.as_chunks_mut::<R>().0 {
        let input = *block;
        let mut first = First::<T, R, false, R> {
            input: &input,
            output: block,
            blocks: &[0],
            split,
        };
        first.run_columns::<1>(0);
    }
}

/// Joins R transforms of length `len`, one after another in `block`.
/// `SPLIT_IN` and `SPLIT_OUT` describe the chunk layout before and after the pass.
/// `FIXED` means the input block length is known at compile time.
pub(super) struct Join<
    'a,
    T,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const FIXED: bool,
> {
    pub(super) block: &'a mut [Complex<T>],
    pub(super) len: usize,
    pub(super) twiddles: &'a [Complex<T>],
}

impl<
    T: FftScalar,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const FIXED: bool,
> Join<'_, T, R, INVERSE, SPLIT_IN, SPLIT_OUT, FIXED>
{
    #[inline(always)]
    pub(super) fn run(mut self) {
        self.run_all::<R>(self.len, SPLIT_IN || SPLIT_OUT);
    }
}

trait Pass {
    /// Transform LANES columns, starting with this one.
    fn run_columns<const LANES: usize>(&mut self, column: usize);

    #[inline(always)]
    fn run_all<const R: usize>(&mut self, columns: usize, split: bool) {
        let mut column = 0;
        while loop_width(columns - column, R, split) == CHUNK {
            self.run_columns::<CHUNK>(column);
            column += CHUNK;
        }
        if loop_width(columns - column, R, split) == HALF {
            self.run_columns::<HALF>(column);
            column += HALF;
        }
        while column < columns {
            self.run_columns::<1>(column);
            column += 1;
        }
    }
}

/// Columns in the next loop.
const fn loop_width(remaining: usize, radix: usize, split: bool) -> usize {
    match remaining {
        // TODO: Remove this line and the `split` parameter once our minimum Rust version fixes
        // this AVX2 miscompile: https://github.com/rust-lang/rust/issues/168414
        _ if radix == 2 && !split => 1,
        CHUNK.. => CHUNK,
        HALF.. if radix > 3 => HALF,
        _ => 1,
    }
}

struct First<'a, T, const R: usize, const INVERSE: bool, const N: usize> {
    input: &'a [Complex<T>; N],
    output: &'a mut [Complex<T>; N],
    blocks: &'a [u32],
    split: bool,
}

impl<T: FftScalar, const R: usize, const INVERSE: bool, const N: usize> Pass
    for First<'_, T, R, INVERSE, N>
{
    #[inline(always)]
    fn run_columns<const LANES: usize>(&mut self, column: usize) {
        let stride = N / R;
        assert!(column + LANES <= stride);
        let blocks: &[u32; LANES] = self.blocks[column..].first_chunk().unwrap();
        let mut re = [[MaybeUninit::uninit(); R]; LANES];
        let mut im = [[MaybeUninit::uninit(); R]; LANES];
        butterflies::<T, R, INVERSE, LANES>(
            |r, lane| {
                let row = &self.input[r * stride + column..][..LANES];
                Split::new(ScalarBackend(row[lane].re), ScalarBackend(row[lane].im))
            },
            |k, lane, v| {
                re[lane][k].write(v.re.0);
                im[lane][k].write(v.im.0);
            },
        );
        for lane in 0..LANES {
            // The minimum shows LLVM that the block fits.
            let start = (blocks[lane] as usize).min(N - R);
            let block = parts_mut(&mut self.output[start..][..R]);
            for k in 0..R {
                let [a, b] = part_offsets(k, self.split);
                // SAFETY: Kernels write every bin.
                (block[a], block[b]) =
                    unsafe { (re[lane][k].assume_init(), im[lane][k].assume_init()) };
            }
        }
    }
}

impl<
    T: FftScalar,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const FIXED: bool,
> Pass for Join<'_, T, R, INVERSE, SPLIT_IN, SPLIT_OUT, FIXED>
{
    #[inline(always)]
    fn run_columns<const LANES: usize>(&mut self, column: usize) {
        let len = self.len;
        assert!(column + LANES <= len && self.block.len() >= R * len);
        let (roots, rest) = self.twiddles.split_at(LANES * (R - 1));
        self.twiddles = rest;
        let roots = parts(roots);
        // Cells, because a lane can overwrite its own inputs.
        let block = Cell::from_mut(parts_mut(self.block)).as_slice_of_cells();
        let row = |r: usize| {
            let start = 2 * (r * len + column);
            // SAFETY: r < R, so the assertion above covers the row. A check would be
            // slow if `len` is not a constant.
            unsafe { block.get_unchecked(start..start + 2 * LANES) }
        };

        let read = |r: usize, lane: usize| {
            let [re, im] = part_offsets(lane, SPLIT_IN).map(|i| ScalarBackend(row(r)[i].get()));
            let value = Split::new(re, im);
            if r == 0 {
                value
            } else {
                let at = 2 * (r - 1) * LANES + lane;
                value.rotated::<INVERSE>(ScalarBackend(roots[at]), ScalarBackend(roots[at + LANES]))
            }
        };
        let write = |k: usize, lane: usize, v: Value<T>| {
            let [re, im] = part_offsets(lane, SPLIT_OUT);
            row(k)[re].set(v.re.0);
            row(k)[im].set(v.im.0);
        };

        // Writing in place needs a constant distance between rows and one layout, or LLVM
        // cannot tell that the lanes are independent.
        if FIXED && SPLIT_IN == SPLIT_OUT {
            butterflies::<T, R, INVERSE, LANES>(read, write);
        } else {
            let mut bins = [[MaybeUninit::uninit(); LANES]; R];
            butterflies::<T, R, INVERSE, LANES>(read, |k, lane, v| {
                bins[k][lane].write(v);
            });
            for (k, row) in bins.iter().enumerate() {
                for (lane, v) in row.iter().enumerate() {
                    // SAFETY: Kernels write every bin.
                    write(k, lane, unsafe { v.assume_init() });
                }
            }
        }
    }
}

/// Where sample i of a row keeps its real and imaginary parts.
#[inline(always)]
const fn part_offsets(i: usize, split: bool) -> [usize; 2] {
    if split {
        let re = i / CHUNK * CHUNK + i;
        [re, re + CHUNK]
    } else {
        [2 * i, 2 * i + 1]
    }
}

/// The loop that LLVM vectorizes. `read` and `write` take a row and a lane.
#[inline(always)]
fn butterflies<T: FftScalar, const R: usize, const INVERSE: bool, const LANES: usize>(
    read: impl Fn(usize, usize) -> Value<T>,
    mut write: impl FnMut(usize, usize, Value<T>),
) {
    for lane in 0..LANES {
        let mut io = Lane {
            read: |r| read(r, lane),
            write: |k, v| write(k, lane, v),
        };
        Radix::<Value<T>, R, INVERSE>::run(&mut io, &mut [MaybeUninit::uninit(); R]);
    }
}

type Value<T> = Split<T, ScalarBackend<T>>;

struct Lane<Read, Write> {
    read: Read,
    write: Write,
}

impl<V, Read: Fn(usize) -> V, Write: FnMut(usize, V)> Port<V> for Lane<Read, Write> {
    #[inline(always)]
    fn read(&self, i: usize) -> V {
        (self.read)(i)
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        (self.write)(k, v);
    }
}
