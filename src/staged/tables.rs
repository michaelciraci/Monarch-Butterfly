//! Twiddles and input order.
use super::lanes::{Lanes, arrange};
use super::plan::{FirstPass, Plan, chosen};
use crate::{Complex, FftScalar};

/// Room for 2N roots.
type Flat<T, const N: usize> = [[Complex<T>; N]; 2];

const fn push<T: Copy, const N: usize>(out: &mut Flat<T, N>, at: &mut usize, value: Complex<T>) {
    out[*at / N][*at % N] = value;
    *at += 1;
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
    /// Tables for length n, given its real and imaginary roots.
    pub(super) const fn new<V: Lanes<T, W>, const W: usize>(
        n: usize,
        roots: &[Complex<T>; N],
    ) -> Self {
        let plan = chosen::<T>(n, W);
        let mut out = Self {
            twiddles: [[roots[0]; N]; 2],
            edges: [[roots[0]; N]; 2],
            blocks: [0; N],
        };
        let mut len = plan.radices[0];
        let (mut at, mut edge, mut s) = (0, 0, 1);
        while s < plan.passes {
            let radix = plan.radices[s];
            let step = n / (len * radix);
            let mut base = 0;
            while base < len {
                let full = base + W <= len;
                let mut r = 1;
                while r < radix {
                    if len < W {
                        // Too few columns for a vector. `pad` arranges these.
                        let mut column = 0;
                        while column < len {
                            push(&mut out.edges, &mut edge, roots[column * r * step]);
                            column += 1;
                        }
                    } else {
                        // The last group can repeat columns.
                        let first = if full { base } else { len - W };
                        let mut row = [roots[0]; W];
                        let mut lane = 0;
                        while lane < W {
                            row[lane] = roots[(first + V::ORDER[lane]) * r * step];
                            lane += 1;
                        }
                        let rotation = arrange(&row, V::SPLIT);
                        let mut i = 0;
                        while i < V::ROWS * W {
                            let value = rotation[i / W][i % W];
                            if full {
                                push(&mut out.twiddles, &mut at, value);
                            } else {
                                push(&mut out.edges, &mut edge, value);
                            }
                            i += 1;
                        }
                    }
                    r += 1;
                }
                base += W;
            }
            len *= radix;
            s += 1;
        }
        let mut column = 0;
        while column < n / plan.radices[0] {
            out.blocks[column] = output_block(&plan, n, column) as u32;
            column += 1;
        }
        out
    }

    /// The sample each position starts with when the first pass is in place.
    pub(super) const fn order(&self, n: usize, lanes: usize, load: &[u32; N]) -> [u32; N] {
        let plan = chosen::<T>(n, lanes);
        let mut order = [0; N];
        let mut i = 0;
        while i < n {
            let columns = n / plan.radices[0];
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
