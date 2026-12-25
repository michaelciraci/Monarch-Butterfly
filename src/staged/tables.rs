//! Twiddles and the input order, computed at compile time.
use super::lanes::{arrange, Lanes};
use super::plan::{chosen, FirstPass};
use crate::{Complex, FftScalar};

/// Room for 2N roots.
type Flat<T, const N: usize> = [[Complex<T>; N]; 2];

const fn push<T: Copy, const N: usize>(out: &mut Flat<T, N>, at: &mut usize, value: Complex<T>) {
    out[*at / N][*at % N] = value;
    *at += 1;
}

/// Everything a transform reads. Later passes need fewer than N twiddles in
/// total, in groups of W per radix input.
/// Interleaved values store both rows of each `Rotation`, and split ones the
/// first. Blocks shorter than W keep plain roots.
#[repr(C, align(64))]
pub(super) struct Tables<T, V, const W: usize, const N: usize> {
    pub(super) twiddles: Flat<T, N>,
    /// The last W columns of passes that do not divide into full vectors, or
    /// all of them in natural order if there are fewer than W.
    pub(super) edges: Flat<T, N>,
    /// Output block for each column of the first pass.
    pub(super) blocks: [u32; N],
    lanes: core::marker::PhantomData<V>,
}

impl<T: FftScalar, V: Lanes<T, W>, const W: usize, const N: usize> Tables<T, V, W, N> {
    /// Tables for length n, given its real and imaginary roots.
    pub(super) const fn new(n: usize, roots: &[Complex<T>; N]) -> Self {
        let plan = chosen::<T>(n, W);
        let mut out = Self {
            twiddles: [[roots[0]; N]; 2],
            edges: [[roots[0]; N]; 2],
            blocks: [0; N],
            lanes: core::marker::PhantomData,
        };
        let mut len = plan.radices[0];
        let (mut at, mut edge, mut s) = (0, 0, 1);
        while s < plan.passes {
            let radix = plan.radices[s];
            let step = n / (len * radix);
            let mut base = 0;
            while base < len {
                let full = base + W <= len;
                // An edge repeats earlier columns if there are enough.
                let first = if full { base } else { len.saturating_sub(W) };
                let count = if len < W { len } else { W };
                let mut r = 1;
                while r < radix {
                    let mut row = [roots[0]; W];
                    let mut lane = 0;
                    while lane < count {
                        let k = if len < W {
                            lane
                        } else {
                            first + V::ORDER[lane]
                        };
                        row[lane] = roots[k * r * step];
                        lane += 1;
                    }
                    let rotation = arrange(&row, V::SPLIT);
                    let mut lane = 0;
                    while lane < count * if len >= W { V::ROWS } else { 1 } {
                        let value = if len < W {
                            row[lane]
                        } else {
                            rotation[lane / W][lane % W]
                        };
                        if full {
                            push(&mut out.twiddles, &mut at, value);
                        } else {
                            push(&mut out.edges, &mut edge, value);
                        }
                        lane += 1;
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
            let (mut rest, mut span, mut block, mut s) = (column, n, 0, plan.passes);
            while s > 1 {
                s -= 1;
                span /= plan.radices[s];
                block += rest % plan.radices[s] * span;
                rest /= plan.radices[s];
            }
            out.blocks[column] = block as u32;
            column += 1;
        }
        out
    }

    /// The sample each position starts with when the first pass is in place.
    /// `load` orders the samples within a column for a nested large prime.
    pub(super) const fn order(&self, n: usize, load: &[u32; N]) -> [u32; N] {
        let plan = chosen::<T>(n, W);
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
