//! One pass per radix for any length built from the radix kernels.
//!
//! Lengths, strides and factors are values computed from N. Only the radix is
//! a const argument, so every length shares the same passes. The first pass
//! reads the input in digit-reversed blocks and transposes. Later passes work
//! in place, with W adjacent columns per butterfly, and end in natural order.
use super::radix::{has_radix, with_rader_slots, Kernel, Port};
use super::{Complex, FftRoots, FftScalar, Pack, SimdBackend, Tile};
use crate::factors::factorize;
use crate::planner::RADER_PLANS;

const MAX_PASSES: usize = 16;
// Finish the early passes on one block of this size before the next block.
const CACHE_BYTES: usize = 16 * 1024;

/// Radices of each pass, in the order they run.
#[derive(Copy, Clone)]
pub struct Plan {
    pub radices: [usize; MAX_PASSES],
    pub passes: usize,
}

// Work per point: arithmetic, a twiddle, a load and a store, and reloads for
// values that do not fit in registers. Relative units, the same for every N.
const fn cost(r: usize) -> usize {
    let registers = if cfg!(target_arch = "aarch64") {
        32
    } else {
        16
    };
    20 * factorize(r).radix_sum() + 60 + 40 * (2 * r + 2).saturating_sub(registers) / r
}

// Work per point for a pass that joins transforms of length `len`.
const fn pass_cost(r: usize, len: usize, lanes: usize, bytes: usize) -> usize {
    // Fewer columns than lanes need padded copies, which stall. Only lengths
    // such as 7^3 have no other choice.
    if len < lanes {
        return 5 * cost(r);
    }
    // Whole vectors, including repeated lanes.
    let work = cost(r) * len.next_multiple_of(lanes) / len;
    // Rows a multiple of 4 KiB apart share cache sets, usually 8 ways each.
    if (len * bytes).is_multiple_of(4096) && r > 8 {
        return work * 3 / 2;
    }
    work
}

/// The cheapest radices for n, or None without kernels for all its factors.
/// `bytes` is the size of a sample. A shortest path over the divisors of n,
/// where each pass multiplies the transform length by its radix.
pub const fn plan(n: usize, lanes: usize, bytes: usize) -> Option<Plan> {
    // More than any length below a million has.
    const MAX_DIVISORS: usize = 256;
    let mut lengths = [0; MAX_DIVISORS];
    let mut costs = [usize::MAX; MAX_DIVISORS];
    let mut radices = [0; MAX_DIVISORS];
    let mut count = 0;
    let mut len = 2;
    while len <= n {
        if n.is_multiple_of(len) {
            lengths[count] = len;
            // The first pass needs a full vector of columns.
            if len * lanes <= n && has_radix(len) {
                costs[count] = cost(len) + 30 * (len.next_multiple_of(lanes) - len) / len;
                radices[count] = len;
            }
            let mut i = 0;
            while i < count {
                let r = len / lengths[i];
                if len.is_multiple_of(lengths[i]) && costs[i] < usize::MAX && has_radix(r) {
                    let total = costs[i] + pass_cost(r, lengths[i], lanes, bytes);
                    if total < costs[count] {
                        costs[count] = total;
                        radices[count] = r;
                    }
                }
                i += 1;
            }
            count += 1;
        }
        len += 1;
    }
    if count == 0 || costs[count - 1] == usize::MAX {
        return None;
    }
    // Walk back from n, then reverse.
    let mut plan = Plan {
        radices: [1; MAX_PASSES],
        passes: 0,
    };
    let mut i = count;
    let mut len = n;
    while i > 0 {
        i -= 1;
        if lengths[i] == len {
            plan.radices[plan.passes] = radices[i];
            plan.passes += 1;
            len /= radices[i];
        }
    }
    let mut i = 0;
    while i < plan.passes / 2 {
        plan.radices.swap(i, plan.passes - 1 - i);
        i += 1;
    }
    Some(plan)
}

// Between passes that divide into full vectors, W complex slots hold W real
// values and then W imaginary values. Other passes stay interleaved.
#[inline(always)]
fn put<T: FftScalar, S: SimdBackend<T>, const W: usize>(
    out: &mut [Complex<T>; W],
    value: Pack<T, S>,
) {
    const { assert!(S::LANES == W) }
    let ptr = out.as_mut_ptr().cast::<T>();
    // SAFETY: Complex<T> is a repr(C) pair, so the array holds 2W scalars.
    unsafe {
        S::store(ptr, value.re);
        S::store(ptr.add(W), value.im);
    }
}

#[inline(always)]
fn get<T: FftScalar, S: SimdBackend<T>, const W: usize>(x: &[Complex<T>; W]) -> Pack<T, S> {
    const { assert!(S::LANES == W) }
    let ptr = x.as_ptr().cast::<T>();
    // SAFETY: Complex<T> is a repr(C) pair, so the array holds 2W scalars.
    unsafe {
        Pack {
            re: S::load(ptr),
            im: S::load(ptr.add(W)),
        }
    }
}

#[inline(always)]
fn rotate<T: FftScalar, S: SimdBackend<T>, const W: usize, const INV: bool>(
    x: Pack<T, S>,
    cos: &[T; W],
    sin: &[T; W],
) -> Pack<T, S> {
    const { assert!(S::LANES == W) }
    // SAFETY: Both arrays hold W initialized scalars.
    let (c, s) = unsafe { (S::load(cos.as_ptr()), S::load(sin.as_ptr())) };
    let neg = S::sub(S::splat(-T::zero()), s);
    let (minus, plus) = if INV { (neg, s) } else { (s, neg) };
    Pack {
        re: S::mul_add(x.re, c, S::mul(x.im, minus)),
        im: S::mul_add(x.im, c, S::mul(x.re, plus)),
    }
}

/// Everything a transform reads. Later passes need fewer than N twiddles in
/// total, stored as they are read: W cosines and W sines per radix input.
#[repr(C, align(64))]
struct Tables<T, S, const W: usize, const N: usize> {
    twiddles: [[T; N]; 2],
    /// The last W columns of passes that do not divide into full vectors, or
    /// all of them in natural order if there are fewer than W.
    edges: [[T; N]; 2],
    /// Output block for each column of the first pass.
    blocks: [u32; N],
    lanes: core::marker::PhantomData<S>,
}

const fn chosen<T>(n: usize, lanes: usize) -> Plan {
    plan(n, lanes, size_of::<Complex<T>>()).expect("no radix kernels for this length")
}

impl<T: FftRoots<N>, S: Tile<T, W>, const W: usize, const N: usize> Tables<T, S, W, N> {
    const PLAN: Plan = chosen::<T>(N, W);

    const TABLES: Self = {
        let plan = Self::PLAN;
        let mut out = Self {
            twiddles: [[T::ROOT_RE[0]; N], [T::ROOT_IM[0]; N]],
            edges: [[T::ROOT_RE[0]; N], [T::ROOT_IM[0]; N]],
            blocks: [0; N],
            lanes: core::marker::PhantomData,
        };
        let mut len = plan.radices[0];
        let (mut at, mut edge, mut s) = (0, 0, 1);
        while s < plan.passes {
            let radix = plan.radices[s];
            let step = N / (len * radix);
            let mut base = 0;
            while base < len {
                let full = base + W <= len;
                // An edge repeats earlier columns if there are enough.
                let first = if full { base } else { len.saturating_sub(W) };
                let mut r = 1;
                while r < radix {
                    let mut lane = 0;
                    while lane < W && lane < len {
                        let k = if len < W {
                            lane
                        } else {
                            first + S::ORDER[lane]
                        };
                        let root = k * r * step;
                        let (re, im) = (T::ROOT_RE[root], T::ROOT_IM[root]);
                        if full {
                            out.twiddles[0][at] = re;
                            out.twiddles[1][at] = im;
                            at += 1;
                        } else {
                            out.edges[0][edge] = re;
                            out.edges[1][edge] = im;
                            edge += 1;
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
        while column < N / plan.radices[0] {
            let (mut rest, mut span, mut block, mut s) = (column, N, 0, plan.passes);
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
    };
}

struct Input<'a, T: FftScalar, S: Tile<T, W>, const W: usize, const R: usize> {
    input: &'a [Complex<T>],
    base: usize,
    stride: usize,
    bins: [Pack<T, S>; R],
}
impl<T: FftScalar, S: Tile<T, W>, const W: usize, const R: usize> Port<Pack<T, S>>
    for Input<'_, T, S, W, R>
{
    #[inline(always)]
    fn read(&self, r: usize) -> Pack<T, S> {
        let x = self.input[self.base + r * self.stride..].first_chunk();
        let (re, im) = S::split_lanes(x.unwrap());
        Pack { re, im }
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: Pack<T, S>) {
        self.bins[k] = v;
    }
}

type First<T> = fn(&[Complex<T>], &mut [Complex<T>], &[u32]);

/// Transform W columns at a time and transpose them into their output blocks.
#[inline(never)]
fn first<T: FftScalar, S: Tile<T, W>, const W: usize, const R: usize, const INV: bool>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
    blocks: &[u32],
) where
    Pack<T, S>: Kernel,
{
    let columns = input.len() / R;
    let zero = S::splat(T::zero());
    let zero = [Pack::<T, S> { re: zero, im: zero }; R];
    let mut work = zero;
    let mut port = Input {
        input,
        base: 0,
        stride: columns,
        bins: zero,
    };
    for base in (0..columns).step_by(W) {
        // The input is immutable, so the last group can repeat columns.
        let base = base.min(columns - W);
        port.base = base;
        Pack::run::<R, INV, _>(&mut port, &mut work);
        let blocks: &[u32; W] = blocks[base..].first_chunk().unwrap();
        let mut start = 0;
        while start < R {
            // Overlap the last tile. Pad only if R is shorter than a vector.
            let row = if R < W { 0 } else { start.min(R - W) };
            let rows: [_; W] = core::array::from_fn(|k| &port.bins[(row + S::ORDER[k]).min(R - 1)]);
            let re = S::transpose_from(rows.map(|v| &v.re));
            let im = S::transpose_from(rows.map(|v| &v.im));
            for lane in 0..W {
                let (re, im) = (re[lane], im[lane]);
                let dest = &mut output[blocks[S::ORDER[lane]] as usize + row..];
                if R.is_multiple_of(W) {
                    put::<T, S, W>(dest.first_chunk_mut().unwrap(), Pack { re, im });
                } else if R > W {
                    S::join_lanes(re, im, dest.first_chunk_mut().unwrap());
                } else {
                    let mut out = [Complex::new(T::zero(), T::zero()); W];
                    S::join_lanes(re, im, &mut out);
                    dest[..R].copy_from_slice(&out[..R]);
                }
            }
            start += W;
        }
    }
}

// One group of W columns, `stride` apart. SPLIT groups hold W real values and
// then W imaginary values. HOLD keeps the results in `bins` instead.
struct Group<
    'a,
    T: FftScalar,
    S: Tile<T, W>,
    const W: usize,
    const R: usize,
    const INV: bool,
    const IN: bool,
    const OUT: bool,
    const HOLD: bool,
> {
    data: *mut Complex<T>,
    stride: usize,
    cos: &'a [[T; W]],
    sin: &'a [[T; W]],
    bins: &'a mut [Pack<T, S>; R],
}
impl<
        T: FftScalar,
        S: Tile<T, W>,
        const W: usize,
        const R: usize,
        const INV: bool,
        const IN: bool,
        const OUT: bool,
        const HOLD: bool,
    > Port<Pack<T, S>> for Group<'_, T, S, W, R, INV, IN, OUT, HOLD>
{
    #[inline(always)]
    fn read(&self, r: usize) -> Pack<T, S> {
        debug_assert!(r < R);
        // SAFETY: `pass` checks that all R chunks of W samples are in bounds.
        let x = unsafe { &*self.data.add(r * self.stride).cast::<[Complex<T>; W]>() };
        let x = if IN {
            get::<T, S, W>(x)
        } else {
            let (re, im) = S::split_lanes(x);
            Pack { re, im }
        };
        if r == 0 {
            x
        } else {
            rotate::<T, S, W, INV>(x, &self.cos[r - 1], &self.sin[r - 1])
        }
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: Pack<T, S>) {
        debug_assert!(k < R);
        if HOLD {
            self.bins[k] = v;
            return;
        }
        // SAFETY: As in `read`. The port has exclusive access to the data.
        let out = unsafe { &mut *self.data.add(k * self.stride).cast::<[Complex<T>; W]>() };
        if OUT {
            put::<T, S, W>(out, v);
        } else {
            S::join_lanes(v.re, v.im, out);
        }
    }
}

/// `pass` for one block with fewer than W columns.
#[inline(never)]
fn pad<T: FftScalar, S: Tile<T, W>, const W: usize, const R: usize, const INV: bool>(
    block: &mut [Complex<T>],
    len: usize,
    edges: [&[T]; 2],
) where
    Pack<T, S>: Kernel,
{
    let zero = S::splat(T::zero());
    let mut bins = [Pack::<T, S> { re: zero, im: zero }; R];
    let mut work = bins;
    let mut row = [Complex::new(T::zero(), T::zero()); W];
    for (r, v) in bins.iter_mut().enumerate() {
        row[..len].copy_from_slice(&block[r * len..][..len]);
        let (re, im) = S::split_lanes(&row);
        *v = Pack { re, im };
        if r > 0 {
            let [cos, sin] = edges.map(|t| {
                let t = &t[(r - 1) * len..][..len];
                core::array::from_fn(|i| *t.get(S::ORDER[i]).unwrap_or(&T::zero()))
            });
            *v = rotate::<T, S, W, INV>(*v, &cos, &sin);
        }
    }
    Pack::run::<R, INV, _>(&mut bins, &mut work);
    for (r, v) in bins.iter().enumerate() {
        S::join_lanes(v.re, v.im, &mut row);
        block[r * len..][..len].copy_from_slice(&row[..len]);
    }
}

type Pass<T> = fn(&mut [Complex<T>], usize, [&[T]; 2], [&[T]; 2]);

/// Join R transforms of length `len` in every block of `len * R` samples.
#[inline(never)]
fn pass<
    T: FftScalar,
    S: Tile<T, W>,
    const W: usize,
    const R: usize,
    const INV: bool,
    const IN: bool,
    const OUT: bool,
>(
    data: &mut [Complex<T>],
    len: usize,
    twiddles: [&[T]; 2],
    edges: [&[T]; 2],
) where
    Pack<T, S>: Kernel,
{
    let zero = S::splat(T::zero());
    let zero = [Pack::<T, S> { re: zero, im: zero }; R];
    let (mut work, mut bins) = (zero, zero);
    let [cos, sin] = twiddles.map(|t| t.as_chunks::<W>().0);
    let full = len / W;
    assert!(len > 0 && cos.len() == full * (R - 1) && sin.len() == cos.len());
    // Partial groups are never split, since `len` is not a multiple of W.
    let partial = !IN && !OUT && !len.is_multiple_of(W);
    for block in data.chunks_exact_mut(len * R) {
        let start = block.as_mut_ptr();
        // Transform an overlapping edge before its columns are overwritten.
        if partial && len > W {
            let [cos, sin] = edges.map(|t| t.as_chunks::<W>().0);
            let mut port = Group::<T, S, W, R, INV, false, false, true> {
                // SAFETY: W < len, and every chunk ends with its row.
                data: unsafe { start.add(len - W) },
                stride: len,
                cos,
                sin,
                bins: &mut bins,
            };
            Pack::run::<R, INV, _>(&mut port, &mut work);
        }
        let groups = cos.chunks_exact(R - 1).zip(sin.chunks_exact(R - 1));
        for (g, (cos, sin)) in groups.enumerate() {
            let mut port = Group::<T, S, W, R, INV, IN, OUT, false> {
                // SAFETY: g < len / W, so each chunk stays inside its row.
                data: unsafe { start.add(g * W) },
                stride: len,
                cos,
                sin,
                bins: &mut bins,
            };
            Pack::run::<R, INV, _>(&mut port, &mut work);
        }
        if partial && len > W {
            for (row, v) in block.chunks_exact_mut(len).zip(&bins) {
                S::join_lanes(v.re, v.im, row[len - W..].first_chunk_mut().unwrap());
            }
        } else if partial {
            pad::<T, S, W, R, INV>(block, len, edges);
        }
    }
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
    ([$($slot:literal)*] [$($r:literal)*] $radix:expr, $kernel:ident) => {
        match $radix {
            $($r => $kernel!($r),)*
            // Longer primes, whose kernels use Rader.
            p => match RADER_PLANS.slot[p] {
                $($slot => $kernel!({ RADER_PLANS.inner[$slot] + 1 }),)*
                _ => panic!("missing radix kernel"),
            },
        }
    };
}

pub(super) struct Kernels<T: FftScalar> {
    plan: Plan,
    first: First<T>,
    later: [Pass<T>; MAX_PASSES],
}

pub(super) const fn kernels<
    T: FftScalar,
    S: Tile<T, W>,
    const W: usize,
    const N: usize,
    const INV: bool,
>() -> Kernels<T>
where
    Pack<T, S>: Kernel,
{
    const {
        let plan = chosen::<T>(N, W);
        macro_rules! start {
            ($r:expr) => {
                first::<T, S, W, $r, INV> as First<T>
            };
        }
        let first = radices!(plan.radices[0], start);
        let mut later: [Pass<T>; MAX_PASSES] = [|_, _, _, _| unreachable!(); MAX_PASSES];
        let mut len = plan.radices[0];
        // Values stay split between passes that divide into full vectors.
        let mut split = len.is_multiple_of(W);
        let mut s = 1;
        while s < plan.passes {
            let out = len.is_multiple_of(W) && s + 1 < plan.passes;
            macro_rules! next {
                ($r:expr) => {
                    match (split, out) {
                        (true, true) => pass::<T, S, W, $r, INV, true, true> as Pass<T>,
                        (true, false) => pass::<T, S, W, $r, INV, true, false>,
                        (false, true) => pass::<T, S, W, $r, INV, false, true>,
                        (false, false) => pass::<T, S, W, $r, INV, false, false>,
                    }
                };
            }
            later[s] = radices!(plan.radices[s], next);
            split = out;
            len *= plan.radices[s];
            s += 1;
        }
        Kernels { plan, first, later }
    }
}

#[inline(always)]
fn run<T: FftScalar, S, const W: usize, const N: usize>(
    kernels: &Kernels<T>,
    tables: &Tables<T, S, W, N>,
    x: &[Complex<T>],
    y: &mut [Complex<T>],
) {
    assert!(x.len() == N && y.len() == N);
    let plan = &kernels.plan;
    (kernels.first)(x, y, &tables.blocks[..N / plan.radices[0]]);
    // Run passes on `data` while their blocks fit, and return the first one
    // that does not, with its length and table offsets.
    let sweep = |data: &mut [Complex<T>], from: (usize, usize, usize, usize), limit: usize| {
        let (mut s, mut len, mut at, mut edge) = from;
        while s < plan.passes && len * plan.radices[s] <= limit {
            let radix = plan.radices[s];
            let used = len / W * W * (radix - 1);
            let tail = if len.is_multiple_of(W) {
                0
            } else {
                W.min(len) * (radix - 1)
            };
            kernels.later[s](
                data,
                len,
                [
                    &tables.twiddles[0][at..][..used],
                    &tables.twiddles[1][at..][..used],
                ],
                [
                    &tables.edges[0][edge..][..tail],
                    &tables.edges[1][edge..][..tail],
                ],
            );
            at += used;
            edge += tail;
            len *= radix;
            s += 1;
        }
        (s, len, at, edge)
    };
    let mut state = (1, plan.radices[0], 0, 0);
    let limit = CACHE_BYTES / size_of::<Complex<T>>();
    if N > limit {
        let mut block = plan.radices[0];
        let mut s = 1;
        while s < plan.passes && block * plan.radices[s] <= limit {
            block *= plan.radices[s];
            s += 1;
        }
        let from = state;
        for data in y.chunks_exact_mut(block) {
            state = sweep(data, from, block);
        }
    }
    sweep(y, state, N);
}

/// FFTs of any length whose factors all have radix kernels.
pub trait Staged: FftScalar {
    fn staged<const N: usize, const INV: bool>(x: &[Complex<Self>], y: &mut [Complex<Self>]);
}

macro_rules! implement {
    ($t:ty) => {
        impl Staged for $t {
            fn staged<const N: usize, const INV: bool>(
                x: &[Complex<Self>],
                y: &mut [Complex<Self>],
            ) {
                type S = <$t as FftScalar>::Simd;
                const W: usize = <S as crate::SimdBackend<$t>>::LANES;
                // Borrow the tables where the scalar is concrete, or LLVM may
                // copy them to the stack.
                run::<$t, S, W, N>(
                    const { &kernels::<$t, S, W, N, INV>() },
                    const { &Tables::<$t, S, W, N>::TABLES },
                    x,
                    y,
                );
            }
        }
    };
}
implement!(f32);
implement!(f64);

#[cfg(test)]
mod tests {
    use super::*;

    // Small enough for Miri. 98 and 343 pad with eight lanes, 135 overlaps
    // its last columns and 64 divides into full vectors throughout.
    #[test]
    fn matches_the_definition() {
        fn check<const N: usize, const INV: bool>() {
            let x: [Complex<f64>; N] = core::array::from_fn(|i| {
                Complex::new((i * i % 31) as f64 - 15.0, (i * 7 % 13) as f64 - 6.0)
            });
            let single = x.map(|z| Complex::new(z.re as f32, z.im as f32));
            let mut y = [Complex::new(f64::NAN, f64::NAN); N];
            let mut y32 = [Complex::new(f32::NAN, f32::NAN); N];
            f64::staged::<N, INV>(&x, &mut y);
            f32::staged::<N, INV>(&single, &mut y32);
            for k in 0..N {
                let mut sum = Complex::new(0.0, 0.0);
                for (i, &z) in x.iter().enumerate() {
                    let w = <f64 as FftRoots<N>>::VALUES[i * k % N];
                    sum += z * if INV { w } else { w.conj() };
                }
                assert!((sum - y[k]).norm() < 1e-10 * N as f64, "{N} bin {k}");
                let y32 = Complex::new(y32[k].re as f64, y32[k].im as f64);
                assert!((sum - y32).norm() < 1e-4 * N as f64, "{N} f32 bin {k}");
            }
        }
        check::<64, false>();
        check::<98, true>();
        check::<135, false>();
        check::<343, true>();
    }
}
