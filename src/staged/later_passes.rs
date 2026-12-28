//! The passes after the first, which run in place.
use super::lanes::{StageVector, arrange};
use super::plan::{FirstPass, MAX_PASSES, Plan, expect_plan};
use super::radix::{Port, Work, radix_transform, written};
use super::tables::{Tables, root_counts};
use crate::with_const::with_const;
use crate::{Complex, FftScalar};
use core::mem::MaybeUninit;

// Early passes finish one block of this size before the next.
const CACHE_BYTES: usize = 16 * 1024;

pub(super) struct LaterPasses<T: FftScalar> {
    count: usize,
    steps: [Step<T>; MAX_PASSES],
}

#[derive(Copy, Clone)]
struct Step<T: FftScalar> {
    pass: Pass<T>,
    /// Lengths before and after the pass.
    len: usize,
    joined: usize,
    /// Ranges of the tables.
    twiddles: (usize, usize),
    edges: (usize, usize),
}

type Pass<T> = fn(&mut [Complex<T>], usize, &[Complex<T>], &[Complex<T>]);

/// Every pass after the first, for length n. They are compiled for their lengths if
/// n is N and fits in the cache.
pub(super) const fn later_passes<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const INVERSE: bool,
    const N: usize,
>(
    n: usize,
) -> LaterPasses<T> {
    // Not on microcontrollers, to save flash.
    let fixed = cfg!(any(target_arch = "x86_64", target_arch = "aarch64"))
        && n == N
        && n * size_of::<Complex<T>>() <= CACHE_BYTES;
    let plan = expect_plan::<T>(n, W);
    let mut len = plan.radices[0];
    let unused: Pass<T> = |_, _, _, _| unreachable!();
    let mut steps = [Step {
        pass: unused,
        len,
        joined: len,
        twiddles: (0, 0),
        edges: (0, 0),
    }; MAX_PASSES];
    let (mut twiddle_start, mut edge_start) = (0, 0);
    let mut s = 1;
    while s < plan.passes {
        let radix = plan.radices[s];
        let split_in = split_after::<T, V, W>(&plan, s - 1);
        let split_out = split_after::<T, V, W>(&plan, s);
        let (twiddles, edges) = root_counts(len, radix, W, V::ROWS);
        let twiddle_end = twiddle_start + twiddles;
        let edge_end = edge_start + edges;
        steps[s - 1] = Step {
            pass: pass_for::<T, V, W, INVERSE, N>(s, radix, split_in, split_out, fixed),
            len,
            joined: len * radix,
            twiddles: (twiddle_start, twiddle_end),
            edges: (edge_start, edge_end),
        };
        (twiddle_start, edge_start) = (twiddle_end, edge_end);
        len *= radix;
        s += 1;
    }
    LaterPasses {
        count: s - 1,
        steps,
    }
}

/// Whether pass s leaves real and imaginary parts apart in memory. The last pass
/// never does, since it writes the result.
const fn split_after<T: FftScalar, V: StageVector<T, W>, const W: usize>(
    plan: &Plan,
    s: usize,
) -> bool {
    if !V::SPLIT || s + 1 == plan.passes {
        return false;
    }
    if s == 0 {
        // Standalone kernels always finish interleaved.
        matches!(plan.first, FirstPass::Lanes) && plan.radices[0].is_multiple_of(W)
    } else {
        plan.length_before(s).is_multiple_of(W)
    }
}

/// Turns the choices for pass s into const arguments.
const fn pass_for<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const INVERSE: bool,
    const N: usize,
>(
    s: usize,
    radix: usize,
    split_in: bool,
    split_out: bool,
    fixed: bool,
) -> Pass<T> {
    with_const!(const R = radix; match (split_in, split_out) {
        (true, true) => select_pass::<T, V, W, R, INVERSE, true, true, N>(s, fixed),
        (true, false) => select_pass::<T, V, W, R, INVERSE, true, false, N>(s, fixed),
        (false, true) => select_pass::<T, V, W, R, INVERSE, false, true, N>(s, fixed),
        (false, false) => select_pass::<T, V, W, R, INVERSE, false, false, N>(s, fixed),
    })
}

/// Run every pass after the first in place, on samples in block order.
#[inline(always)]
pub(super) fn run_later<T: FftScalar, const N: usize>(
    later: &LaterPasses<T>,
    tables: &Tables<T, N>,
    y: &mut [Complex<T>],
) {
    let run = |step: &Step<T>, data: &mut [Complex<T>]| {
        let twiddles = &tables.twiddles.as_flattened()[step.twiddles.0..step.twiddles.1];
        let edges = &tables.edges.as_flattened()[step.edges.0..step.edges.1];
        (step.pass)(data, step.len, twiddles, edges);
    };
    let mut steps = &later.steps[..later.count];
    // Finish these passes on one block before the next.
    let limit = CACHE_BYTES / size_of::<Complex<T>>();
    if y.len() > limit {
        let fit = steps.iter().take_while(|step| step.joined <= limit).count();
        let (early, late) = steps.split_at(fit);
        if let Some(last) = early.last() {
            for block in y.chunks_exact_mut(last.joined) {
                for step in early {
                    run(step, block);
                }
            }
        }
        steps = late;
    }
    for step in steps {
        run(step, y);
    }
}

/// The function for pass s, compiled for its length if `fixed`.
const fn select_pass<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const N: usize,
>(
    s: usize,
    fixed: bool,
) -> Pass<T> {
    match s {
        1 if fixed => fixed_pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, N, 1>,
        2 if fixed => fixed_pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, N, 2>,
        3 if fixed => fixed_pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, N, 3>,
        _ => shared_pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT>,
    }
}

/// `pass` compiled for step S of length N, which short transforms need.
#[inline(never)]
fn fixed_pass<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const N: usize,
    const S: usize,
>(
    data: &mut [Complex<T>],
    _len: usize,
    twiddles: &[Complex<T>],
    edges: &[Complex<T>],
) {
    let data: &mut [Complex<T>; N] = data.try_into().unwrap();
    let len = const { expect_plan::<T>(N, W).length_before(S) };
    pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT>(data, len, twiddles, edges);
}

/// `pass` for any length.
#[inline(never)]
fn shared_pass<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
>(
    data: &mut [Complex<T>],
    len: usize,
    twiddles: &[Complex<T>],
    edges: &[Complex<T>],
) {
    pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT>(data, len, twiddles, edges);
}

/// One butterfly on W adjacent columns, whose R inputs are `stride` apart.
/// SPLIT_IN and SPLIT_OUT describe the memory layout. BUFFER_OUTPUT saves the
/// overlapping last group in `bins` until the other groups have read their inputs.
struct Group<
    'a,
    T: FftScalar,
    V,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const BUFFER_OUTPUT: bool,
> {
    data: *mut Complex<T>,
    stride: usize,
    roots: &'a [Complex<T>],
    bins: &'a mut Work<V, R>,
}
impl<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const BUFFER_OUTPUT: bool,
> Port<V> for Group<'_, T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, BUFFER_OUTPUT>
{
    #[inline(always)]
    fn read(&self, r: usize) -> V {
        debug_assert!(r < R);
        // SAFETY: `pass` checks that all R chunks of W samples are in bounds.
        let x = unsafe { &*self.data.add(r * self.stride).cast::<[Complex<T>; W]>() };
        let x = if SPLIT_IN {
            V::load_split(x)
        } else {
            V::load(x)
        };
        if r == 0 {
            x
        } else {
            let at = (r - 1) * V::ROWS * W;
            debug_assert!(at + V::ROWS * W <= self.roots.len());
            // SAFETY: `pass` checks that the slice holds R - 1 rotations.
            unsafe { x.rotate::<INVERSE>(self.roots.as_ptr().add(at).cast()) }
        }
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        debug_assert!(k < R);
        if BUFFER_OUTPUT {
            self.bins[k].write(v);
            return;
        }
        // SAFETY: As in `read`. The port has exclusive access to the data.
        let out = unsafe { &mut *self.data.add(k * self.stride).cast::<[Complex<T>; W]>() };
        if SPLIT_OUT {
            v.store_split(out);
        } else {
            v.store(out);
        }
    }
}

/// Join R transforms of length `len` in every block of `len * R` samples.
#[inline(always)]
fn pass<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
>(
    data: &mut [Complex<T>],
    len: usize,
    twiddles: &[Complex<T>],
    edges: &[Complex<T>],
) {
    let mut work = [MaybeUninit::uninit(); R];
    let mut bins: Work<V, R> = [MaybeUninit::uninit(); R];
    // Roots of one group of columns.
    let group = (R - 1) * V::ROWS * W;
    assert!(len > 0 && twiddles.len() == len / W * group);
    let partial = !SPLIT_IN && !SPLIT_OUT && !len.is_multiple_of(W);
    assert!(!partial || len < W || edges.len() == group);
    // `chunks_exact` divides, which is slow for short transforms.
    let mut rest = data;
    while let Some((block, after)) = rest.split_at_mut_checked(len * R) {
        rest = after;
        let start = block.as_mut_ptr();
        // Transform an overlapping edge before its columns are overwritten.
        if partial && len > W {
            let mut port = Group::<T, V, W, R, INVERSE, false, false, true> {
                // SAFETY: W < len, and every chunk ends with its row.
                data: unsafe { start.add(len - W) },
                stride: len,
                roots: edges,
                bins: &mut bins,
            };
            radix_transform::<T, V, W, R, INVERSE, _>(&mut port, &mut work);
        }
        for g in 0..len / W {
            let mut port = Group::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, false> {
                // SAFETY: g < len / W, so each chunk stays inside its row.
                data: unsafe { start.add(g * W) },
                stride: len,
                // SAFETY: Checked above.
                roots: unsafe { twiddles.get_unchecked(g * group..(g + 1) * group) },
                bins: &mut bins,
            };
            radix_transform::<T, V, W, R, INVERSE, _>(&mut port, &mut work);
        }
        if partial && len > W {
            // SAFETY: The kernel for the edge wrote every bin.
            let bins = unsafe { written(&bins) };
            for (r, v) in bins.iter().enumerate() {
                v.store(block[(r + 1) * len - W..].first_chunk_mut().unwrap());
            }
        } else if partial {
            pad::<T, V, W, R, INVERSE>(block, len, edges);
        }
    }
}

/// `pass` for one block with fewer than W columns.
#[inline(never)]
fn pad<T: FftScalar, V: StageVector<T, W>, const W: usize, const R: usize, const INVERSE: bool>(
    block: &mut [Complex<T>],
    len: usize,
    edges: &[Complex<T>],
) {
    let zero = Complex::new(T::zero(), T::zero());
    let mut bins = [V::zero(); R];
    let mut work = [MaybeUninit::uninit(); R];
    let mut row = [zero; W];
    for (r, v) in bins.iter_mut().enumerate() {
        row[..len].copy_from_slice(&block[r * len..][..len]);
        *v = V::load(&row);
        if r > 0 {
            let edge = &edges[(r - 1) * len..][..len];
            let roots = core::array::from_fn(|i| *edge.get(V::ORDER[i]).unwrap_or(&zero));
            // SAFETY: `arrange` returns every row.
            *v = unsafe { v.rotate::<INVERSE>(arrange(&roots, V::SPLIT).as_ptr()) };
        }
    }
    radix_transform::<T, V, W, R, INVERSE, _>(&mut bins, &mut work);
    for (r, v) in bins.iter().enumerate() {
        v.store(&mut row);
        block[r * len..][..len].copy_from_slice(&row[..len]);
    }
}
