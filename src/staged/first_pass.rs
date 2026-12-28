//! The first pass, which transposes.
use super::lanes::StageVector;
use super::radix::{Port, Work, radix_transform, written};
use crate::{Complex, FftScalar};
use core::mem::MaybeUninit;

pub(super) type First<T> = fn(&[Complex<T>], &mut [Complex<T>], &[u32]);

/// `first_pass` compiled for length N.
#[inline(never)]
pub(super) fn fixed_first_pass<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const N: usize,
>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
    blocks: &[u32],
) {
    let input: &[Complex<T>; N] = input.try_into().unwrap();
    let output: &mut [Complex<T>; N] = output.try_into().unwrap();
    first_pass::<T, V, W, R, INVERSE>(input, output, blocks);
}

struct Input<'a, T: FftScalar, V, const W: usize, const R: usize> {
    input: &'a [Complex<T>],
    base: usize,
    stride: usize,
    bins: Work<V, R>,
}
impl<T: FftScalar, V: StageVector<T, W>, const W: usize, const R: usize> Port<V>
    for Input<'_, T, V, W, R>
{
    #[inline(always)]
    fn read(&self, r: usize) -> V {
        V::load(
            self.input[self.base + r * self.stride..]
                .first_chunk()
                .unwrap(),
        )
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        self.bins[k].write(v);
    }
}

/// Transform W columns at a time and transpose them into their output blocks.
#[inline(always)]
fn first_pass<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
    blocks: &[u32],
) {
    let columns = input.len() / R;
    assert!(columns >= W && blocks.len() == columns);
    let mut work = [MaybeUninit::uninit(); R];
    let mut port = Input::<T, V, W, R> {
        input,
        base: 0,
        stride: columns,
        bins: [MaybeUninit::uninit(); R],
    };
    for base in (0..columns).step_by(W) {
        // The last group can repeat columns.
        let base = base.min(columns - W);
        port.base = base;
        radix_transform::<T, V, W, R, INVERSE, _>(&mut port, &mut work);
        // SAFETY: Kernels write every bin.
        let bins = unsafe { written(&port.bins) };
        let blocks: &[u32; W] = blocks[base..].first_chunk().unwrap();
        write_rows(bins, output, |lane| blocks[lane] as usize);
    }
}

// Transpose the bins of W transforms into rows of R samples.
#[inline(always)]
fn write_rows<T: FftScalar, V: StageVector<T, W>, const W: usize, const R: usize>(
    bins: &[V; R],
    output: &mut [Complex<T>],
    start: impl Fn(usize) -> usize,
) {
    for tile in (0..R).step_by(W) {
        // Overlap the last tile. Pad only if R is shorter than a vector.
        let row = if R < W { 0 } else { tile.min(R - W) };
        let rows = V::transpose(core::array::from_fn(|k| {
            &bins[(row + V::ORDER[k]).min(R - 1)]
        }));
        for (lane, v) in rows.iter().enumerate() {
            let dest = &mut output[start(V::ORDER[lane]) + row..];
            if R < W {
                let mut out = [Complex::new(T::zero(), T::zero()); W];
                v.store(&mut out);
                dest[..R].copy_from_slice(&out[..R]);
            } else if R.is_multiple_of(W) {
                v.store_split(dest.first_chunk_mut().unwrap());
            } else {
                v.store(dest.first_chunk_mut().unwrap());
            }
        }
    }
}

/// Inline so the prime kernel can read a column with a constant stride.
#[inline(always)]
pub(super) fn solo<T: FftScalar, const R: usize, const INVERSE: bool>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
    blocks: &[u32],
) {
    let columns = blocks.len();
    assert!(input.len() == R * columns);
    for (c, &block) in blocks.iter().enumerate() {
        let out = output[block as usize..].first_chunk_mut::<R>().unwrap();
        crate::planner::prime_transform::<T, R, INVERSE, _>(|r| &input[r * columns + c], out);
    }
}

pub(super) type FirstInPlace<T> = fn(&mut [Complex<T>]);

/// `solo` for samples that are already in block order.
#[inline(never)]
pub(super) fn solo_in_place<T: FftScalar, const R: usize>(data: &mut [Complex<T>]) {
    for block in data.as_chunks_mut::<R>().0 {
        let input = *block;
        crate::planner::prime_transform::<T, R, false, _>(|r| &input[r], block);
    }
}

/// `first_pass` for samples that are already in block order, always forward.
#[inline(never)]
pub(super) fn first_pass_in_place<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
>(
    data: &mut [Complex<T>],
) {
    let blocks = data.len() / R;
    assert!(blocks >= W && data.len() == blocks * R);
    let mut work = [MaybeUninit::uninit(); R];
    let mut run = |data: &[Complex<T>]| {
        let mut bins = read_rows::<T, V, W, R>(data);
        radix_transform::<T, V, W, R, false, _>(&mut bins, &mut work);
        bins
    };
    // Transform an overlapping last group before its blocks are overwritten.
    let whole = blocks / W * W;
    let last = (whole < blocks).then(|| run(&data[(blocks - W) * R..]));
    for group in data[..whole * R].chunks_exact_mut(W * R) {
        write_rows(&run(group), group, |lane| lane * R);
    }
    if let Some(bins) = last {
        write_rows(&bins, &mut data[(blocks - W) * R..], |lane| lane * R);
    }
}

// Reads rows of R samples, with row i in lane i.
#[inline(always)]
fn read_rows<T: FftScalar, V: StageVector<T, W>, const W: usize, const R: usize>(
    data: &[Complex<T>],
) -> [V; R] {
    let mut out = [V::zero(); R];
    for tile in (0..R).step_by(W) {
        let row = if R < W { 0 } else { tile.min(R - W) };
        // Loads and transposes permute lanes. This order undoes both.
        let rows: [V; W] = core::array::from_fn(|i| {
            let block = &data[V::ORDER[i] * R + row..];
            if R < W {
                let mut padded = [Complex::new(T::zero(), T::zero()); W];
                padded[..R].copy_from_slice(&block[..R]);
                V::load(&padded)
            } else {
                V::load(block.first_chunk().unwrap())
            }
        });
        let columns = V::transpose(rows.each_ref());
        for (lane, &v) in columns.iter().enumerate() {
            if let Some(out) = out.get_mut(row + V::ORDER[lane]) {
                *out = v;
            }
        }
    }
    out
}
