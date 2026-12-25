//! The first pass, which transposes, and the later ones, which run in place.
use super::lanes::{arrange, Lanes};
use super::plan::{chosen, length_before, FirstPass, MAX_PASSES};
use super::radix::{direct_slot, with_rader_slots, written, Port, Work, DIRECT};
use super::tables::Tables;
use crate::planner::RADER_PLANS;
use crate::{Complex, FftRoots, FftScalar};
use core::mem::MaybeUninit;

// Finish the early passes on one block of this size before the next block.
const CACHE_BYTES: usize = 16 * 1024;

struct Input<'a, T: FftScalar, V, const W: usize, const R: usize> {
    input: &'a [Complex<T>],
    base: usize,
    stride: usize,
    bins: Work<V, R>,
}
impl<T: FftScalar, V: Lanes<T, W>, const W: usize, const R: usize> Port<V>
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

pub(super) type First<T> = fn(&[Complex<T>], &mut [Complex<T>], &[u32]);

// Transpose the bins of W transforms into rows of R samples, one per lane.
// Values stay split if R divides into full vectors.
#[inline(always)]
fn write_rows<T: FftScalar, V: Lanes<T, W>, const W: usize, const R: usize>(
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

/// Transform W columns at a time and transpose them into their output blocks.
#[inline(always)]
fn first<T: FftScalar, V: Lanes<T, W>, const W: usize, const R: usize, const INV: bool>(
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
        // The input is immutable, so the last group can repeat columns.
        let base = base.min(columns - W);
        port.base = base;
        V::run::<R, INV, _>(&mut port, &mut work);
        // SAFETY: Kernels write every bin.
        let bins = unsafe { written(&port.bins) };
        let blocks: &[u32; W] = blocks[base..].first_chunk().unwrap();
        write_rows(bins, output, |lane| blocks[lane] as usize);
    }
}

/// `first` with a standalone kernel, one column at a time.
#[inline(never)]
pub(super) fn solo<T: FftRoots<R>, const R: usize, const INV: bool>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
    blocks: &[u32],
) {
    let columns = blocks.len();
    assert!(input.len() == R * columns);
    let mut samples = [Complex::new(T::zero(), T::zero()); R];
    for (c, &block) in blocks.iter().enumerate() {
        for (x, &y) in samples.iter_mut().zip(input[c..].iter().step_by(columns)) {
            *x = y;
        }
        crate::planner::transform::<R, INV, T>(&samples, &mut output[block as usize..][..R]);
    }
}

pub(super) type Start<T> = fn(&mut [Complex<T>]);

/// `solo` for samples that are already in block order.
#[inline(never)]
pub(super) fn solo_in_place<T: FftRoots<R>, const R: usize>(data: &mut [Complex<T>]) {
    let mut samples = [Complex::new(T::zero(), T::zero()); R];
    for block in data.as_chunks_mut::<R>().0 {
        samples.copy_from_slice(block);
        crate::planner::transform::<R, false, T>(&samples, block);
    }
}

/// `first` for samples that are already in block order, always forward.
#[inline(never)]
pub(super) fn start<T: FftScalar, V: Lanes<T, W>, const W: usize, const R: usize>(
    data: &mut [Complex<T>],
) {
    let blocks = data.len() / R;
    assert!(blocks >= W && data.len() == blocks * R);
    let mut work = [MaybeUninit::uninit(); R];
    let mut run = |data: &[Complex<T>]| {
        let mut bins = read_rows::<T, V, W, R>(data);
        V::run::<R, false, _>(&mut bins, &mut work);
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

// Rows of R samples, with row i in lane i of every value.
#[inline(always)]
fn read_rows<T: FftScalar, V: Lanes<T, W>, const W: usize, const R: usize>(
    data: &[Complex<T>],
) -> [V; R] {
    let mut out = [V::zero(); R];
    for tile in (0..R).step_by(W) {
        let row = if R < W { 0 } else { tile.min(R - W) };
        // Loads and transposes each permute lanes. Undo both by reading rows
        // in the lane order.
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

// One group of W columns, `stride` apart. SPLIT groups hold W real values and
// then W imaginary values. HOLD keeps the results in `bins` instead.
struct Group<
    'a,
    T: FftScalar,
    V,
    const W: usize,
    const R: usize,
    const INV: bool,
    const IN: bool,
    const OUT: bool,
    const HOLD: bool,
> {
    data: *mut Complex<T>,
    stride: usize,
    roots: &'a [Complex<T>],
    bins: &'a mut Work<V, R>,
}
impl<
        T: FftScalar,
        V: Lanes<T, W>,
        const W: usize,
        const R: usize,
        const INV: bool,
        const IN: bool,
        const OUT: bool,
        const HOLD: bool,
    > Port<V> for Group<'_, T, V, W, R, INV, IN, OUT, HOLD>
{
    #[inline(always)]
    fn read(&self, r: usize) -> V {
        debug_assert!(r < R);
        // SAFETY: `pass` checks that all R chunks of W samples are in bounds.
        let x = unsafe { &*self.data.add(r * self.stride).cast::<[Complex<T>; W]>() };
        let x = if IN { V::load_split(x) } else { V::load(x) };
        if r == 0 {
            x
        } else {
            let at = (r - 1) * V::ROWS * W;
            debug_assert!(at + V::ROWS * W <= self.roots.len());
            // SAFETY: `pass` checks that the slice holds R - 1 rotations.
            unsafe { x.rotate::<INV>(self.roots.as_ptr().add(at).cast()) }
        }
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        debug_assert!(k < R);
        if HOLD {
            self.bins[k].write(v);
            return;
        }
        // SAFETY: As in `read`. The port has exclusive access to the data.
        let out = unsafe { &mut *self.data.add(k * self.stride).cast::<[Complex<T>; W]>() };
        if OUT {
            v.store_split(out);
        } else {
            v.store(out);
        }
    }
}

/// `pass` for one block with fewer than W columns.
#[inline(never)]
fn pad<T: FftScalar, V: Lanes<T, W>, const W: usize, const R: usize, const INV: bool>(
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
            *v = unsafe { v.rotate::<INV>(arrange(&roots, V::SPLIT).as_ptr()) };
        }
    }
    V::run::<R, INV, _>(&mut bins, &mut work);
    for (r, v) in bins.iter().enumerate() {
        v.store(&mut row);
        block[r * len..][..len].copy_from_slice(&row[..len]);
    }
}

type Pass<T> = fn(&mut [Complex<T>], usize, &[Complex<T>], &[Complex<T>]);

/// Join R transforms of length `len` in every block of `len * R` samples.
#[inline(always)]
fn pass<
    T: FftScalar,
    V: Lanes<T, W>,
    const W: usize,
    const R: usize,
    const INV: bool,
    const IN: bool,
    const OUT: bool,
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
    // Partial groups are never split, since `len` is not a multiple of W.
    let partial = !IN && !OUT && !len.is_multiple_of(W);
    assert!(!partial || len < W || edges.len() == group);
    // `chunks_exact` would divide, which short transforms notice.
    let mut rest = data;
    while let Some((block, after)) = rest.split_at_mut_checked(len * R) {
        rest = after;
        let start = block.as_mut_ptr();
        // Transform an overlapping edge before its columns are overwritten.
        if partial && len > W {
            let mut port = Group::<T, V, W, R, INV, false, false, true> {
                // SAFETY: W < len, and every chunk ends with its row.
                data: unsafe { start.add(len - W) },
                stride: len,
                roots: edges,
                bins: &mut bins,
            };
            V::run::<R, INV, _>(&mut port, &mut work);
        }
        for g in 0..len / W {
            let mut port = Group::<T, V, W, R, INV, IN, OUT, false> {
                // SAFETY: g < len / W, so each chunk stays inside its row.
                data: unsafe { start.add(g * W) },
                stride: len,
                // SAFETY: Checked above.
                roots: unsafe { twiddles.get_unchecked(g * group..(g + 1) * group) },
                bins: &mut bins,
            };
            V::run::<R, INV, _>(&mut port, &mut work);
        }
        if partial && len > W {
            // SAFETY: The kernel for the edge wrote every bin.
            let bins = unsafe { written(&bins) };
            for (r, v) in bins.iter().enumerate() {
                v.store(block[(r + 1) * len - W..].first_chunk_mut().unwrap());
            }
        } else if partial {
            pad::<T, V, W, R, INV>(block, len, edges);
        }
    }
}

/// `pass` for any length, shared by every transform that uses the radix.
#[inline(never)]
fn shared_pass<
    T: FftScalar,
    V: Lanes<T, W>,
    const W: usize,
    const R: usize,
    const INV: bool,
    const IN: bool,
    const OUT: bool,
>(
    data: &mut [Complex<T>],
    len: usize,
    twiddles: &[Complex<T>],
    edges: &[Complex<T>],
) {
    pass::<T, V, W, R, INV, IN, OUT>(data, len, twiddles, edges);
}

/// `pass` compiled for step S of length N. Short transforms spend a third of
/// their instructions on strides and bounds otherwise.
#[inline(never)]
fn fixed_pass<
    T: FftScalar,
    V: Lanes<T, W>,
    const W: usize,
    const R: usize,
    const INV: bool,
    const IN: bool,
    const OUT: bool,
    const N: usize,
    const S: usize,
>(
    data: &mut [Complex<T>],
    _len: usize,
    twiddles: &[Complex<T>],
    edges: &[Complex<T>],
) {
    let data: &mut [Complex<T>; N] = data.try_into().unwrap();
    let len = const { length_before::<T>(N, W, S) };
    pass::<T, V, W, R, INV, IN, OUT>(data, len, twiddles, edges);
}

/// `first` compiled for length N.
#[inline(never)]
pub(super) fn fixed_first<
    T: FftScalar,
    V: Lanes<T, W>,
    const W: usize,
    const R: usize,
    const INV: bool,
    const N: usize,
>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
    blocks: &[u32],
) {
    let input: &[Complex<T>; N] = input.try_into().unwrap();
    let output: &mut [Complex<T>; N] = output.try_into().unwrap();
    first::<T, V, W, R, INV>(input, output, blocks);
}

// The only literals: one arm per radix kernel. Selecting in a const block
// instantiates the radices a length uses and no others.
macro_rules! radices {
    ($radix:expr, $kernel:ident) => {
        with_rader_slots!(select_radix
            [2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 23 24 25 28 29 31]
            $radix, $kernel)
    };
}
macro_rules! select_radix {
    ([$($slot:literal)*] [$($direct:literal)*] [$($r:literal)*] $radix:expr, $kernel:ident) => {
        match $radix {
            $($r => $kernel!($r),)*
            // Longer primes use Rader, or a direct kernel if it does not apply.
            p => match direct_slot(p) {
                $(Some($direct) => $kernel!({ DIRECT[$direct] }),)*
                _ => match RADER_PLANS.slot[p] {
                    $($slot => $kernel!({ RADER_PLANS.inner[$slot] + 1 }),)*
                    _ => panic!("missing radix kernel"),
                },
            },
        }
    };
}
pub(super) use {radices, select_radix};

pub(super) struct Later<T: FftScalar> {
    count: usize,
    steps: [Step<T>; MAX_PASSES],
}

/// One pass, with everything it needs worked out in advance.
#[derive(Copy, Clone)]
struct Step<T: FftScalar> {
    pass: Pass<T>,
    /// Length of the transforms it joins, and of those it makes.
    len: usize,
    joined: usize,
    /// Ranges of the tables.
    twiddles: (usize, usize),
    edges: (usize, usize),
}

/// Every pass after the first, for length n.
///
/// Passes are compiled for their lengths if n is N and fits in the cache.
pub(super) const fn later<
    T: FftScalar,
    V: Lanes<T, W>,
    const W: usize,
    const INV: bool,
    const N: usize,
>(
    n: usize,
) -> Later<T> {
    let fixed =
        cfg!(target_arch = "x86_64") && n == N && n * size_of::<Complex<T>>() <= CACHE_BYTES;
    let plan = chosen::<T>(n, W);
    let mut len = plan.radices[0];
    let unused: Pass<T> = |_, _, _, _| unreachable!();
    let mut steps = [Step {
        pass: unused,
        len,
        joined: len,
        twiddles: (0, 0),
        edges: (0, 0),
    }; MAX_PASSES];
    let (mut at, mut edge) = (0, 0);
    // Values stay split between passes that divide into full vectors. The
    // standalone kernels always finish interleaved.
    let mut split = V::SPLIT && matches!(plan.first, FirstPass::Lanes) && len.is_multiple_of(W);
    let mut s = 1;
    while s < plan.passes {
        let out = V::SPLIT && len.is_multiple_of(W) && s + 1 < plan.passes;
        macro_rules! next {
            ($r:expr) => {
                match (split, out) {
                    (true, true) => next!($r, true, true),
                    (true, false) => next!($r, true, false),
                    (false, true) => next!($r, false, true),
                    (false, false) => next!($r, false, false),
                }
            };
            ($r:expr, $in:literal, $out:literal) => {
                match s {
                    1 if fixed => fixed_pass::<T, V, W, $r, INV, $in, $out, N, 1> as Pass<T>,
                    2 if fixed => fixed_pass::<T, V, W, $r, INV, $in, $out, N, 2>,
                    3 if fixed => fixed_pass::<T, V, W, $r, INV, $in, $out, N, 3>,
                    _ => shared_pass::<T, V, W, $r, INV, $in, $out>,
                }
            };
        }
        let radix = plan.radices[s];
        let twiddles = at + len / W * W * (radix - 1) * V::ROWS;
        let edges = edge
            + if len.is_multiple_of(W) {
                0
            } else if len < W {
                len * (radix - 1)
            } else {
                W * (radix - 1) * V::ROWS
            };
        steps[s - 1] = Step {
            pass: radices!(radix, next),
            len,
            joined: len * radix,
            twiddles: (at, twiddles),
            edges: (edge, edges),
        };
        (at, edge) = (twiddles, edges);
        split = out;
        len *= radix;
        s += 1;
    }
    Later {
        count: s - 1,
        steps,
    }
}

/// Run every pass after the first in place, on samples in block order.
#[inline(always)]
pub(super) fn join<T: FftScalar, V, const W: usize, const N: usize>(
    later: &Later<T>,
    tables: &Tables<T, V, W, N>,
    y: &mut [Complex<T>],
) {
    let run = |step: &Step<T>, data: &mut [Complex<T>]| {
        let twiddles = &tables.twiddles.as_flattened()[step.twiddles.0..step.twiddles.1];
        let edges = &tables.edges.as_flattened()[step.edges.0..step.edges.1];
        (step.pass)(data, step.len, twiddles, edges);
    };
    let mut steps = &later.steps[..later.count];
    // Finish the passes that fit in the cache on one block before the next.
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
