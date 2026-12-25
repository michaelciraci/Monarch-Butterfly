//! One pass per radix for any length built from the radix kernels.
//!
//! Lengths, strides and factors are values computed from N. Only the radix is
//! a const argument, so every length shares the same passes. The first pass
//! reads the input in digit-reversed blocks and transposes. Later passes work
//! in place, with W adjacent columns per butterfly, and end in natural order.
use super::large::{schedule, Convolution, Schedule};
use super::radix::{direct_slot, has_radix, with_rader_slots, written, Kernel, Port, Work, DIRECT};
use super::{interleaved, Complex, FftRoots, FftScalar, Layout, Pack, Select, SimdBackend, Tile};
use crate::factors::{factorize, is_prime};
use crate::planner::RADER_PLANS;
use core::mem::MaybeUninit;

const MAX_PASSES: usize = 16;
// Large primes P can lead to other large primes through P - 1. Three levels
// cover every length up to 1000 and nearly all up to 20000.
const LEVELS: usize = 3;
// Finish the early passes on one block of this size before the next block.
const CACHE_BYTES: usize = 16 * 1024;

/// Radices of each pass, in the order they run.
#[derive(Copy, Clone)]
pub struct Plan {
    pub radices: [usize; MAX_PASSES],
    pub passes: usize,
    pub first: FirstPass,
    /// Estimated work per point, in the units of `cost`.
    pub cost: usize,
}

/// How the first pass handles its columns.
#[derive(Copy, Clone, PartialEq, Eq)]
pub enum FirstPass {
    /// One column per SIMD lane.
    Lanes,
    /// One column at a time, with the standalone kernel of a prime length.
    Solo,
    /// The same for a prime above `MAX_LEN`, with Rader's algorithm.
    Large,
}

/// Primes whose standalone kernels can run a first pass. One column fills
/// whole vectors by itself, so these need no minimum number of columns.
const SOLO: [usize; 48] = {
    let mut primes = [1; 48];
    let (mut n, mut count) = (29, 0);
    while n <= crate::MAX_LEN {
        if is_prime(n) {
            primes[count] = n;
            count += 1;
        }
        n += 2;
    }
    primes
};

const fn solo_slot(r: usize) -> Option<usize> {
    let mut slot = 0;
    while slot < SOLO.len() {
        if r > 1 && SOLO[slot] == r {
            return Some(slot);
        }
        slot += 1;
    }
    None
}

// Work per point in the units of `cost`, fitted to the standalone primes.
const fn solo_cost(r: usize) -> usize {
    560 + 12 * r
}

// Work per point: arithmetic, a twiddle, a load and a store, and reloads for
// values that do not fit in registers. Relative units, the same for every N.
// Split values take two registers each.
const fn cost(r: usize, bytes: usize) -> usize {
    let registers = if cfg!(target_arch = "aarch64") {
        32
    } else {
        16
    };
    let live = if interleaved(bytes) { r } else { 2 * r } + 2;
    20 * factorize(r).radix_sum() + 60 + 40 * live.saturating_sub(registers) / r
}

// Work per point for a pass that joins transforms of length `len`.
const fn pass_cost(r: usize, len: usize, lanes: usize, bytes: usize) -> usize {
    // Fewer columns than lanes need padded copies, which stall. Only lengths
    // such as 7^3 have no other choice.
    if len < lanes {
        return 5 * cost(r, bytes);
    }
    // Whole vectors, including repeated lanes.
    let work = cost(r, bytes) * len.next_multiple_of(lanes) / len;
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
    nested_plan(n, lanes, bytes, LEVELS)
}

// `levels` limits how often a large prime may lead to another one.
const fn nested_plan(n: usize, lanes: usize, bytes: usize, levels: usize) -> Option<Plan> {
    // More than any length below a million has.
    const MAX_DIVISORS: usize = 256;
    let mut lengths = [0; MAX_DIVISORS];
    let mut costs = [usize::MAX; MAX_DIVISORS];
    let mut radices = [0; MAX_DIVISORS];
    let mut firsts = [FirstPass::Lanes; MAX_DIVISORS];
    let mut count = 0;
    let mut len = 2;
    while len <= n {
        if n.is_multiple_of(len) {
            lengths[count] = len;
            // The first pass needs a full vector of columns.
            if len * lanes <= n && has_radix(len) {
                // Partial groups repeat columns.
                let columns = n / len;
                costs[count] = cost(len, bytes) * columns.next_multiple_of(lanes) / columns
                    + 30 * (len.next_multiple_of(lanes) - len) / len;
                radices[count] = len;
            }
            if solo_slot(len).is_some() && solo_cost(len) < costs[count] {
                costs[count] = solo_cost(len);
                radices[count] = len;
                firsts[count] = FirstPass::Solo;
            }
            if len > crate::MAX_LEN && levels > 0 && is_prime(len) {
                if let Some(inner) = nested_plan(len - 1, lanes, bytes, levels - 1) {
                    // Two inner transforms, a product and three permutations.
                    costs[count] = 2 * inner.cost + 700;
                    radices[count] = len;
                    firsts[count] = FirstPass::Large;
                }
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
        first: FirstPass::Lanes,
        cost: costs[count - 1],
    };
    let mut i = count;
    let mut len = n;
    while i > 0 {
        i -= 1;
        if lengths[i] == len {
            plan.radices[plan.passes] = radices[i];
            plan.passes += 1;
            plan.first = firsts[i];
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

/// W complex samples in the registers of one backend, ready for a butterfly.
pub(super) trait Lanes<T: FftScalar, const W: usize>: Kernel<Scalar = T> {
    /// Real and imaginary parts are in separate registers. Between passes that
    /// divide into full vectors, W samples are then stored as W real values and
    /// W imaginary values.
    const SPLIT: bool;
    /// Rows of a `Rotation` in the tables.
    const ROWS: usize = if Self::SPLIT { 1 } else { 2 };
    /// The sample in each lane after `load`.
    const ORDER: [usize; W];

    fn zero() -> Self;
    fn load(x: &[Complex<T>; W]) -> Self;
    fn store(self, out: &mut [Complex<T>; W]);
    #[inline(always)]
    fn load_split(x: &[Complex<T>; W]) -> Self {
        Self::load(x)
    }
    #[inline(always)]
    fn store_split(self, out: &mut [Complex<T>; W]) {
        self.store(out);
    }
    /// Lane j of row i becomes lane i of row j.
    fn transpose(rows: [&Self; W]) -> [Self; W];
    /// Multiply by W roots in the layout of `arrange`, or by their conjugates
    /// unless INV is set.
    /// # Safety
    /// `roots` must point to `ROWS` rows.
    unsafe fn rotate<const INV: bool>(self, roots: *const [Complex<T>; W]) -> Self;
}

/// Roots for W samples, ready to multiply without a shuffle. Split values use
/// the first row, as W cosines and then W sines. Interleaved values repeat
/// each cosine in the first row and each sine in the second.
pub(super) type Rotation<T, const W: usize> = [[Complex<T>; W]; 2];

const fn arrange<T: FftScalar, const W: usize>(
    roots: &[Complex<T>; W],
    split: bool,
) -> Rotation<T, W> {
    let mut out = [*roots; 2];
    let mut i = 0;
    while i < W {
        let w = roots[i];
        if split {
            // Scalar i of the row is a cosine, and scalar W + i a sine.
            if i % 2 == 0 {
                out[0][i / 2].re = w.re;
            } else {
                out[0][i / 2].im = w.re;
            }
            if (W + i).is_multiple_of(2) {
                out[0][(W + i) / 2].re = w.im;
            } else {
                out[0][(W + i) / 2].im = w.im;
            }
        } else {
            out[0][i] = Complex { re: w.re, im: w.re };
            out[1][i] = Complex { re: w.im, im: w.im };
        }
        i += 1;
    }
    out
}

impl<T: FftScalar, S: Tile<T, W>, const W: usize> Lanes<T, W> for Pack<T, S>
where
    Self: Kernel<Scalar = T>,
{
    const SPLIT: bool = true;
    const ORDER: [usize; W] = S::ORDER;

    #[inline(always)]
    fn zero() -> Self {
        let zero = S::splat(T::zero());
        Pack { re: zero, im: zero }
    }
    #[inline(always)]
    fn load(x: &[Complex<T>; W]) -> Self {
        let (re, im) = S::split_lanes(x);
        Pack { re, im }
    }
    #[inline(always)]
    fn store(self, out: &mut [Complex<T>; W]) {
        S::join_lanes(self.re, self.im, out);
    }
    #[inline(always)]
    fn load_split(x: &[Complex<T>; W]) -> Self {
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
    fn store_split(self, out: &mut [Complex<T>; W]) {
        const { assert!(S::LANES == W) }
        let ptr = out.as_mut_ptr().cast::<T>();
        // SAFETY: Complex<T> is a repr(C) pair, so the array holds 2W scalars.
        unsafe {
            S::store(ptr, self.re);
            S::store(ptr.add(W), self.im);
        }
    }
    #[inline(always)]
    fn transpose(rows: [&Self; W]) -> [Self; W] {
        let re = S::transpose_from(rows.map(|v| &v.re));
        let im = S::transpose_from(rows.map(|v| &v.im));
        core::array::from_fn(|i| Pack {
            re: re[i],
            im: im[i],
        })
    }
    #[inline(always)]
    unsafe fn rotate<const INV: bool>(self, roots: *const [Complex<T>; W]) -> Self {
        // SAFETY: The caller provides one row.
        let Pack { re: c, im: s } = Self::load_split(unsafe { &*roots });
        let neg = S::sub(S::splat(-T::zero()), s);
        let (minus, plus) = if INV { (neg, s) } else { (s, neg) };
        Pack {
            re: S::mul_add(self.re, c, S::mul(self.im, minus)),
            im: S::mul_add(self.im, c, S::mul(self.re, plus)),
        }
    }
}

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
struct Tables<T, V, const W: usize, const N: usize> {
    twiddles: Flat<T, N>,
    /// The last W columns of passes that do not divide into full vectors, or
    /// all of them in natural order if there are fewer than W.
    edges: Flat<T, N>,
    /// Output block for each column of the first pass.
    blocks: [u32; N],
    lanes: core::marker::PhantomData<V>,
}

const fn chosen<T>(n: usize, lanes: usize) -> Plan {
    if n < 2 {
        // Unused levels of nesting.
        return Plan {
            radices: [1; MAX_PASSES],
            passes: 0,
            first: FirstPass::Lanes,
            cost: 0,
        };
    }
    plan(n, lanes, size_of::<Complex<T>>()).expect("no radix kernels for this length")
}

impl<T: FftScalar, V: Lanes<T, W>, const W: usize, const N: usize> Tables<T, V, W, N> {
    /// Tables for length n, given its real and imaginary roots.
    const fn new(n: usize, roots: &[Complex<T>; N]) -> Self {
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
    const fn order(&self, n: usize, load: &[u32; N]) -> [u32; N] {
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

type First<T> = fn(&[Complex<T>], &mut [Complex<T>], &[u32]);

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
fn solo<T: FftRoots<R>, const R: usize, const INV: bool>(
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

type Start<T> = fn(&mut [Complex<T>]);

/// `solo` for samples that are already in block order.
#[inline(never)]
fn solo_in_place<T: FftRoots<R>, const R: usize>(data: &mut [Complex<T>]) {
    let mut samples = [Complex::new(T::zero(), T::zero()); R];
    for block in data.as_chunks_mut::<R>().0 {
        samples.copy_from_slice(block);
        crate::planner::transform::<R, false, T>(&samples, block);
    }
}

/// `first` for samples that are already in block order, always forward.
#[inline(never)]
fn start<T: FftScalar, V: Lanes<T, W>, const W: usize, const R: usize>(data: &mut [Complex<T>]) {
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

// Length of the transforms that pass s joins.
const fn length_before<T>(n: usize, lanes: usize, s: usize) -> usize {
    let plan = chosen::<T>(n, lanes);
    let (mut len, mut i) = (1, 0);
    while i < s {
        len *= plan.radices[i];
        i += 1;
    }
    len
}

/// `first` compiled for length N.
#[inline(never)]
fn fixed_first<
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

struct Later<T: FftScalar> {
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
const fn later<T: FftScalar, V: Lanes<T, W>, const W: usize, const INV: bool, const N: usize>(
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
fn join<T: FftScalar, V, const W: usize, const N: usize>(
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

/// The large prime at a level of nesting for length n, or 0.
const fn large_prime(mut n: usize, level: usize) -> usize {
    let mut i = 0;
    loop {
        let factors = factorize(n);
        let p = if factors.len == 0 {
            0
        } else {
            factors.factors[factors.len - 1]
        };
        if p <= crate::MAX_LEN {
            return 0;
        }
        i += 1;
        if i == level {
            return p;
        }
        n = p - 1;
    }
}

// First passes need roots of other lengths, so the scalar must be concrete.
macro_rules! solo_kernel {
    ([$($slot:literal)*] [$($direct:literal)*] $radix:expr, $kernel:ident) => {
        match solo_slot($radix) {
            $(Some($slot) => $kernel!({ SOLO[$slot] }),)*
            _ => unreachable!(),
        }
    };
}

// One level of nested large primes: a convolution of length P - 1 whose own
// first pass can use the next level.
macro_rules! level {
    ($t:ty, $lanes:ident, $name:ident, $level:literal, $nested:expr, $load:expr) => {
        struct $name<const N: usize, const INV: bool>;
        impl<const N: usize, const INV: bool> $name<N, INV> {
            const P: usize = large_prime(N, $level);
            const M: usize = Self::P.saturating_sub(1);
            const TABLES: Tables<$t, Value, $lanes, N> = Tables::new(Self::M, &roots(Self::M));
            const SCHEDULE: Schedule<N> =
                schedule(Self::P, &Self::TABLES.order(Self::M, &$load), INV);
            const CONVOLUTION: Convolution<$t, N> = {
                let schedule = &Self::SCHEDULE;
                let mut factors = [Complex::new(0.0, 0.0); N];
                let mut i = 0;
                while i < N {
                    let w = schedule.factors[i];
                    factors[i] = Complex::new(w.re as $t, w.im as $t);
                    i += 1;
                }
                // Both directions share the forward inner transform.
                Convolution::new(schedule, factors, $name::<N, false>::inner)
            };

            fn inner(data: &mut [Complex<$t>]) {
                let first = const {
                    let plan = chosen::<$t>(Self::M, $lanes);
                    macro_rules! lanes {
                        ($r:expr) => {
                            start::<$t, Value, $lanes, $r> as Start<$t>
                        };
                    }
                    macro_rules! solo {
                        ($r:expr) => {
                            solo_in_place::<$t, $r> as Start<$t>
                        };
                    }
                    match plan.first {
                        FirstPass::Lanes => radices!(plan.radices[0], lanes),
                        FirstPass::Solo => with_rader_slots!(solo_kernel plan.radices[0], solo),
                        FirstPass::Large => $nested,
                    }
                };
                first(data);
                join(
                    const { &later::<$t, Value, $lanes, false, N>(Self::M) },
                    const { &Self::TABLES },
                    data,
                );
            }

            /// Transforms one column after another, each already in load order.
            #[inline(never)]
            fn columns(data: &mut [Complex<$t>]) {
                let convolution = const { &Self::CONVOLUTION };
                for column in data.chunks_exact_mut(const { Self::P }) {
                    convolution.run(column);
                }
            }
        }
    };
}

/// FFTs of any length whose factors all have kernels.
pub trait Staged: FftScalar {
    /// Columns per butterfly.
    const LANES: usize = <Self::Simd as SimdBackend<Self>>::LANES
        / if interleaved(size_of::<Complex<Self>>()) {
            2
        } else {
            1
        };

    fn staged<const N: usize, const INV: bool>(x: &[Complex<Self>], y: &mut [Complex<Self>]);
}

macro_rules! implement {
    ($t:ident) => {
        mod $t {
            use super::*;
            type Value = <Select<{ interleaved(size_of::<Complex<$t>>()) }> as Layout<$t>>::Value;
            const W: usize = <$t as Staged>::LANES;

            const fn roots<const N: usize>(n: usize) -> [Complex<$t>; N] {
                let mut roots = [Complex::new(0.0, 0.0); N];
                let mut i = 0;
                while i < n {
                    let root = super::super::large::root(i, n);
                    roots[i] = Complex::new(root.re as $t, root.im as $t);
                    i += 1;
                }
                roots
            }

            level!($t, W, Third, 3, unreachable!(), [0; N]);
            level!($t, W, Second, 2, Third::<N, false>::columns, Third::<N, false>::SCHEDULE.load);
            level!($t, W, Outer, 1, Second::<N, false>::columns, Second::<N, false>::SCHEDULE.load);

            /// A first pass with a prime above `MAX_LEN`.
            #[inline(never)]
            fn large_first<const N: usize, const INV: bool>(
                input: &[Complex<$t>],
                output: &mut [Complex<$t>],
                blocks: &[u32],
            ) {
                let load = const { &Outer::<N, INV>::SCHEDULE.load };
                let p = const { Outer::<N, INV>::P };
                assert!(input.len() == blocks.len() * p);
                for (c, &block) in blocks.iter().enumerate() {
                    let column = &mut output[block as usize..][..p];
                    for (y, &i) in column.iter_mut().zip(load) {
                        *y = input[c + i as usize * blocks.len()];
                    }
                    Outer::<N, INV>::columns(column);
                }
            }

            impl Staged for $t {
                fn staged<const N: usize, const INV: bool>(
                    x: &[Complex<Self>],
                    y: &mut [Complex<Self>],
                ) {
                    assert!(x.len() == N && y.len() == N);
                    // Selecting in a const block instantiates one first pass.
                    let first = const {
                        let plan = chosen::<$t>(N, W);
                        macro_rules! lanes {
                            ($r:expr) => {
                                fixed_first::<$t, Value, W, $r, INV, N> as First<$t>
                            };
                        }
                        macro_rules! solo {
                            ($r:expr) => {
                                solo::<$t, $r, INV> as First<$t>
                            };
                        }
                        match plan.first {
                            FirstPass::Lanes => radices!(plan.radices[0], lanes),
                            FirstPass::Solo => with_rader_slots!(solo_kernel plan.radices[0], solo),
                            FirstPass::Large => large_first::<N, INV>,
                        }
                    };
                    // Borrow the tables where the scalar is concrete, or LLVM
                    // may copy them to the stack.
                    let tables = const { &Tables::<$t, Value, W, N>::new(N, &roots(N)) };
                    let later = const { &later::<$t, Value, W, INV, N>(N) };
                    first(x, y, &tables.blocks[..const { N / chosen::<$t>(N, W).radices[0] }]);
                    join(later, tables, y);
                }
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
    // its last columns and 64 divides into full vectors throughout. 74 runs
    // its first pass one column at a time.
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
        check::<74, false>();
        // 211 is a prime above MAX_LEN, and 467 leads to 233.
        check::<211, true>();
        if !cfg!(miri) {
            check::<422, false>();
            check::<467, true>();
        }
    }
}
