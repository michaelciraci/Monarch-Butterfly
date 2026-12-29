//! Twiddles and input order.
use super::lanes::{StageVector, arrange};
use super::plan::{FirstPass, Plan, expect_plan};
use crate::{Complex, FftScalar};

/// Room for 2N roots.
type Flat<T, const N: usize> = [[Complex<T>; N]; 2];

/// Everything a transform reads. Twiddles are in groups of W per radix input, as
/// `Rotation` stores them.
#[repr(C, align(64))]
pub struct Tables<T, const N: usize> {
    pub(super) twiddles: Flat<T, N>,
    /// The last W columns of partial passes, or all if there are fewer.
    pub(super) edges: Flat<T, N>,
    /// Output block for each column of the first pass.
    pub(super) blocks: [u32; N],
}

impl<T: FftScalar, const N: usize> Tables<T, N> {
    /// Tables for length n, given its roots.
    pub(super) const fn new<V: StageVector<T, W>, const W: usize>(
        n: usize,
        roots: &[Complex<T>; N],
    ) -> Self {
        let plan = expect_plan::<T>(n, W);
        let mut out = Self {
            twiddles: [[roots[0]; N]; 2],
            edges: [[roots[0]; N]; 2],
            blocks: [0; N],
        };
        let mut len = plan.radices[0];
        let mut twiddles = out.twiddles.as_flattened_mut();
        let mut edges = out.edges.as_flattened_mut();
        let mut s = 1;
        while s < plan.passes {
            let radix = plan.radices[s];
            let step = n / (len * radix);
            let (full, partial) = root_counts(len, radix, W, V::ROWS);
            let (mut groups, rest) = twiddles.split_at_mut(full);
            twiddles = rest;
            let (edge, rest) = edges.split_at_mut(partial);
            edges = rest;

            let mut base = 0;
            while !groups.is_empty() {
                let (group, rest) = groups.split_at_mut(W * V::ROWS * (radix - 1));
                write_group::<T, V, W>(group, roots, base, step);
                groups = rest;
                base += W;
            }
            if len < W {
                // Store unarranged roots for `pad`.
                let mut i = 0;
                while i < partial {
                    let (r, column) = (1 + i / len, i % len);
                    edge[i] = roots[column * r * step];
                    i += 1;
                }
            } else if partial > 0 {
                // The last group repeats columns from the previous one.
                write_group::<T, V, W>(edge, roots, len - W, step);
            }
            len *= radix;
            s += 1;
        }
        let mut column = 0;
        while column < plan.columns(n) {
            let block = output_block(&plan, n, column);
            assert!(block + plan.radices[0] <= n);
            out.blocks[column] = block as u32;
            column += 1;
        }
        out
    }

    /// The sample each position starts with when the first pass is in place.
    pub(super) const fn order(&self, n: usize, lanes: usize, load: &[u32; N]) -> [u32; N] {
        let plan = expect_plan::<T>(n, lanes);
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

/// Table entries for full groups and the final partial group of a pass.
/// Input zero needs no rotation. A short row is padded by `pad` at run time.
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
        let rotation = arrange(&row, V::SPLIT);
        let mut i = 0;
        while i < V::ROWS * W {
            out[at + i] = rotation[i / W][i % W];
            i += 1;
        }
        at += V::ROWS * W;
        r += 1;
    }
}

/// Where the first pass writes the bins of a column: its digits in reverse order.
const fn output_block(plan: &Plan, n: usize, column: usize) -> usize {
    let (mut rest, mut span, mut block) = (column, n, 0);
    let mut s = plan.passes;
    while s > 1 {
        s -= 1;
        let radix = plan.radices[s];
        span /= radix;
        block += rest % radix * span;
        rest /= radix;
    }
    block
}
