//! Twiddles and input order.
use super::columns;
use super::lanes::{StageVector, arrange_for};
use super::plan::{FirstPass, Plan};
use crate::factors::largest_factor;
use crate::roots::{fill_roots, from_f64_all};
use crate::{Complex, FftScalar};
use core::marker::PhantomData;

/// Room for 2N roots.
type Flat<T, const N: usize> = [[Complex<T>; N]; 2];

/// Everything a transform reads. Twiddles are in groups of W per radix input, as
/// `Rotation` stores them, or in the order of `columns` for one lane.
#[repr(C, align(64))]
pub struct Tables<T, const N: usize> {
    pub(super) twiddles: Flat<T, N>,
    /// The last W columns of partial passes, or all if there are fewer.
    pub(super) edges: Flat<T, N>,
    /// Output block for each column of the first pass.
    pub(super) blocks: [u32; N],
}

impl<T: FftScalar, const N: usize> Tables<T, N> {
    pub(super) const fn new<V: StageVector<T, W>, const W: usize>(
        n: usize,
        roots: &[Complex<T>; N],
    ) -> Self {
        let plan = Plan::new::<T>(n, W);
        let mut out = Self {
            twiddles: [[roots[0]; N]; 2],
            edges: [[roots[0]; N]; 2],
            blocks: [0; N],
        };
        let mut len = plan.first_radix();
        let mut twiddles = out.twiddles.as_flattened_mut();
        let mut edges = out.edges.as_flattened_mut();
        let mut s = 1;
        while s < plan.pass_count() {
            let radix = plan.radix(s);
            let step = n / (len * radix);
            let (full, partial) = root_counts(len, radix, W, V::ROWS);
            let (groups, rest) = twiddles.split_at_mut(full);
            twiddles = rest;
            let (edge, rest) = edges.split_at_mut(partial);
            edges = rest;

            if W == 1 {
                let split = plan.can_split_after(s - 1, W) || plan.can_split_after(s, W);
                columns::write_twiddles(groups, roots, len, radix, step, split);
            } else {
                write_groups::<T, V, W>(groups, edge, roots, len, radix, step);
            }
            len *= radix;
            s += 1;
        }
        let mut column = 0;
        while column < plan.columns(n) {
            let block = plan.output_block(n, column);
            assert!(block + plan.first_radix() <= n);
            out.blocks[column] = block as u32;
            column += 1;
        }
        out
    }

    /// The sample each position starts with when the first pass is in place.
    pub(super) const fn order(&self, n: usize, lanes: usize, load: &[u32; N]) -> [u32; N] {
        let plan = Plan::new::<T>(n, lanes);
        let mut order = [0; N];
        let columns = plan.columns(n);
        let mut i = 0;
        while i < n {
            let (r, column) = (i / columns, i % columns);
            let row = if matches!(plan.first, FirstPass::Large) {
                load[r] as usize
            } else {
                r
            };
            order[self.blocks[column] as usize + r] = (column + row * columns) as u32;
            i += 1;
        }
        order
    }
}

/// The tables of the whole transform at LEVEL 0, and of the convolutions in `LargePass`
/// at the levels above.
pub(crate) struct StagedTables<T, V, const W: usize, const N: usize, const LEVEL: usize>(
    PhantomData<(T, V)>,
);

impl<T: FftScalar, V: StageVector<T, W>, const W: usize, const N: usize, const LEVEL: usize>
    StagedTables<T, V, W, N, LEVEL>
{
    pub(super) const LEN: usize = {
        let mut len = N;
        let mut level = 0;
        while level < LEVEL {
            let p = largest_factor(len);
            assert!(p > crate::MAX_TUNED_LEN);
            len = p - 1;
            level += 1;
        }
        len
    };
    pub(crate) const TABLES: Tables<T, N> = {
        let mut roots = [Complex::ZERO; N];
        fill_roots(&mut roots, Self::LEN);
        Tables::new::<V, W>(Self::LEN, &from_f64_all(&roots))
    };
}

/// Table entries for full groups and the final partial group of a pass.
/// Input zero needs no rotation. `run_short` pads short rows.
pub(super) const fn root_counts(
    len: usize,
    radix: usize,
    width: usize,
    rows: usize,
) -> (usize, usize) {
    let full = len / width * width * rows;
    let edge = if len.is_multiple_of(width) {
        0
    } else if len < width {
        len
    } else {
        width * rows
    };
    (full * (radix - 1), edge * (radix - 1))
}

/// Write the twiddles of one pass, for the full groups and then the partial one.
const fn write_groups<T: FftScalar, V: StageVector<T, W>, const W: usize>(
    mut groups: &mut [Complex<T>],
    edge: &mut [Complex<T>],
    roots: &[Complex<T>],
    len: usize,
    radix: usize,
    step: usize,
) {
    let group_size = W * V::ROWS * (radix - 1);
    let mut base = 0;
    while !groups.is_empty() {
        let (group, rest) = groups.split_at_mut(group_size);
        write_group::<T, V, W>(group, roots, base, step);
        groups = rest;
        base += W;
    }

    if len < W {
        // `run_short` arranges these.
        let mut i = 0;
        while i < edge.len() {
            let (r, column) = (1 + i / len, i % len);
            edge[i] = roots[column * r * step];
            i += 1;
        }
    } else if !edge.is_empty() {
        // The last group repeats columns from the previous one.
        write_group::<T, V, W>(edge, roots, len - W, step);
    }
}

/// Write one rotation per nonzero radix input, in the lane order used by `load`.
const fn write_group<T: FftScalar, V: StageVector<T, W>, const W: usize>(
    out: &mut [Complex<T>],
    roots: &[Complex<T>],
    first: usize,
    step: usize,
) {
    let mut r = 1;
    let mut at = 0;
    while at < out.len() {
        let mut row = [roots[0]; W];
        let mut lane = 0;
        while lane < W {
            row[lane] = roots[(first + V::ORDER[lane]) * r * step];
            lane += 1;
        }
        let rotation = arrange_for::<T, V, W>(&row);
        let mut i = 0;
        while i < V::ROWS * W {
            out[at + i] = rotation[i / W][i % W];
            i += 1;
        }
        at += V::ROWS * W;
        r += 1;
    }
}
