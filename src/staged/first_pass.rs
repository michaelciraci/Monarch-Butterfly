//! The first pass, which transposes.
use super::columns;
use super::lanes::StageVector;
use super::radix::{Port, Radix, Work, written};
use super::tables::StagedTables;
use crate::primes::Column;
use crate::{Complex, FftScalar};
use core::array::from_fn;
use core::marker::PhantomData;
use core::mem::MaybeUninit;

pub(super) type First<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N], &[u32; N]);

struct Input<'a, T: FftScalar, V, const W: usize, const R: usize, const N: usize> {
    input: &'a [Complex<T>; N],
    base: usize,
    bins: Work<V, R>,
}
impl<T: FftScalar, V: StageVector<T, W>, const W: usize, const R: usize, const N: usize> Port<V>
    for Input<'_, T, V, W, R, N>
{
    #[inline(always)]
    fn read(&self, r: usize) -> V {
        let stride = N / R;
        V::load(self.input[self.base + r * stride..].first_chunk().unwrap())
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        self.bins[k].write(v);
    }
}

pub(super) type FirstInPlace<T> = fn(&mut [Complex<T>]);

/// One column at a time, with the kernel of a prime length.
pub(super) struct SoloPass<T, const R: usize>(PhantomData<T>);

impl<T: FftScalar, const R: usize> SoloPass<T, R> {
    /// Inline so the prime kernel can read a column with a constant stride.
    #[inline(always)]
    pub(super) fn run<const INVERSE: bool, const N: usize>(
        input: &[Complex<T>; N],
        output: &mut [Complex<T>; N],
        blocks: &[u32; N],
    ) {
        const { assert!(N.is_multiple_of(R)) }
        let columns = N / R;
        for (c, &block) in blocks[..columns].iter().enumerate() {
            let block = (block as usize).min(N - R);
            let out = output[block..].first_chunk_mut::<R>().unwrap();
            crate::planner::prime_column::<T, R, INVERSE, N>(Column::new(input, c), out);
        }
    }

    /// The same for samples that are already in block order, always forward.
    #[inline(never)]
    pub(super) fn run_in_place(data: &mut [Complex<T>]) {
        for block in data.as_chunks_mut::<R>().0 {
            let input = *block;
            crate::planner::prime_transform::<T, R, false>(&input, block);
        }
    }
}

/// W columns at a time.
pub(super) struct LanesPass<T, V, const W: usize, const R: usize>(PhantomData<(T, V)>);

impl<T: FftScalar, V: StageVector<T, W>, const W: usize, const R: usize> LanesPass<T, V, W, R> {
    #[inline(never)]
    pub(super) fn run<const INVERSE: bool, const N: usize, const OVERLAP: bool>(
        input: &[Complex<T>; N],
        output: &mut [Complex<T>; N],
        blocks: &[u32; N],
    ) {
        const {
            assert!(N.is_multiple_of(R));
            assert!(N / R >= W);
            assert!(OVERLAP != (N / R).is_multiple_of(W));
        }
        if W == 1 {
            return columns::first_pass::<T, R, INVERSE, N>(input, output, blocks);
        }
        let columns = N / R;
        let mut work = [MaybeUninit::uninit(); R];
        let mut port = Input::<T, V, W, R, N> {
            input,
            base: 0,
            bins: [MaybeUninit::uninit(); R],
        };
        for base in (0..columns).step_by(W) {
            // The last group can repeat columns.
            let base = if OVERLAP { base.min(columns - W) } else { base };
            port.base = base;
            Radix::<V, R, INVERSE>::run(&mut port, &mut work);
            // SAFETY: Kernels write every bin.
            let bins = unsafe { written(&port.bins) };
            let blocks: &[u32; W] = blocks[base..].first_chunk().unwrap();
            // `Tables::new` checks the blocks. The minimum shows LLVM that they fit.
            let starts = blocks.map(|block| (block as usize).min(N - R));
            Self::write_rows(bins, output, starts);
        }
    }

    /// Select the in-place kernel for the first pass of a convolution.
    pub(super) const fn in_place<const N: usize, const LEVEL: usize>() -> FirstInPlace<T> {
        if (StagedTables::<T, V, W, N, LEVEL>::LEN / R).is_multiple_of(W) {
            Self::run_in_place::<N, LEVEL, false>
        } else {
            Self::run_in_place::<N, LEVEL, true>
        }
    }

    /// Transform blocks already in order, always forward.
    #[inline(never)]
    fn run_in_place<const N: usize, const LEVEL: usize, const OVERLAP: bool>(
        data: &mut [Complex<T>],
    ) {
        let data = &mut data[..const { StagedTables::<T, V, W, N, LEVEL>::LEN }];
        if W == 1 {
            return columns::first_pass_in_place::<T, R>(data);
        }
        let blocks = data.len() / R;
        assert!(blocks >= W);
        assert!(data.len() == blocks * R);
        let mut work = [MaybeUninit::uninit(); R];
        let mut run = |data: &[Complex<T>]| {
            let mut bins = Self::read_rows(data);
            Radix::<V, R, false>::run(&mut bins, &mut work);
            bins
        };
        let starts = from_fn(|lane| lane * R);
        // Transform an overlapping last group before its blocks are overwritten.
        debug_assert_eq!(OVERLAP, !blocks.is_multiple_of(W));
        let whole = if OVERLAP { blocks / W * W } else { blocks };
        let last = OVERLAP.then(|| run(&data[(blocks - W) * R..]));
        for group in data[..whole * R].chunks_exact_mut(W * R) {
            Self::write_rows(&run(group), group, starts);
        }
        if let Some(bins) = last {
            Self::write_rows(&bins, &mut data[(blocks - W) * R..], starts);
        }
    }

    #[inline(always)]
    fn write_rows(bins: &[V; R], output: &mut [Complex<T>], starts: [usize; W]) {
        if R < W {
            // One padded tile.
            let rows = V::transpose(from_fn(|k| &bins[V::ORDER[k].min(R - 1)]));
            for (lane, v) in rows.iter().enumerate() {
                let mut padded = [Complex::new(T::zero(), T::zero()); W];
                v.store(&mut padded);
                let start = starts[V::ORDER[lane]];
                output[start..start + R].copy_from_slice(&padded[..R]);
            }
        } else if R.is_multiple_of(W) {
            for row in (0..R).step_by(W) {
                // The minimum shows LLVM that the rows fit.
                let rows = V::transpose(from_fn(|k| &bins[(row + V::ORDER[k]).min(R - 1)]));
                for (lane, v) in rows.iter().enumerate() {
                    let start = starts[V::ORDER[lane]];
                    let block = &mut output[start..start + R];
                    v.store_split(block[row..].first_chunk_mut().unwrap());
                }
            }
        } else {
            for tile in (0..R).step_by(W) {
                // The last tile overlaps the previous one.
                let row = tile.min(R - W);
                let rows = V::transpose(from_fn(|k| &bins[(row + V::ORDER[k]).min(R - 1)]));
                for (lane, v) in rows.iter().enumerate() {
                    let start = starts[V::ORDER[lane]];
                    let block = &mut output[start..start + R];
                    v.store(block[row..].first_chunk_mut().unwrap());
                }
            }
        }
    }

    /// Loads and transposes permute lanes. `V::ORDER` undoes both.
    #[inline(always)]
    fn read_rows(data: &[Complex<T>]) -> [V; R] {
        let mut out = [V::zero(); R];
        if R < W {
            // One padded tile.
            let rows: [V; W] = from_fn(|i| {
                let mut padded = [Complex::new(T::zero(), T::zero()); W];
                padded[..R].copy_from_slice(&data[V::ORDER[i] * R..][..R]);
                V::load(&padded)
            });
            let columns = V::transpose(rows.each_ref());
            for (lane, &v) in columns.iter().enumerate() {
                if let Some(out) = out.get_mut(V::ORDER[lane]) {
                    *out = v;
                }
            }
        } else {
            for tile in (0..R).step_by(W) {
                // The last tile can overlap the previous one.
                let row = tile.min(R - W);
                let rows: [V; W] =
                    from_fn(|i| V::load(data[V::ORDER[i] * R + row..].first_chunk().unwrap()));
                let columns = V::transpose(rows.each_ref());
                for (lane, &v) in columns.iter().enumerate() {
                    // Always in range, but indexing spills more registers on AVX-512.
                    if let Some(out) = out.get_mut(row + V::ORDER[lane]) {
                        *out = v;
                    }
                }
            }
        }
        out
    }
}
