//! Radix kernels: one short transform in every SIMD lane.
//!
//! Most radices are a single butterfly. Radix 16 runs as 2 x 8 to limit live
//! registers. Primes beyond the butterfly catalogue use Rader's algorithm.
use super::super::super::mixed::{has_butterfly, inlined_butterfly as butterfly};
use super::super::MixedValue;
use super::{Complex, FftRoots, FftScalar, Pack};
use crate::kernels::Rader;
use crate::planner::RADER_PLANS;
use core::mem::MaybeUninit;

// The most even split into two butterflies, for Rader's inner transform.
// With 16 registers, the larger one runs first, without twiddles.
const fn split(n: usize) -> Option<(usize, usize)> {
    let mut best = None;
    let mut p = 2;
    while p * p <= n {
        if n.is_multiple_of(p) && has_butterfly(p) && has_butterfly(n / p) {
            best = if cfg!(target_arch = "aarch64") {
                Some((p, n / p))
            } else {
                Some((n / p, p))
            };
        }
        p += 1;
    }
    best
}

// Unused slots and lengths without a split are never instantiated.
const fn factor(slot: usize, second: bool) -> usize {
    match split(RADER_PLANS.inner[slot]) {
        Some((p, q)) => {
            if second {
                q
            } else {
                p
            }
        }
        None => 1,
    }
}

const fn has_rader(r: usize) -> bool {
    r < RADER_PLANS.slot.len() && RADER_PLANS.slot[r] != usize::MAX && split(r - 1).is_some()
}

/// Whether a pass can use this radix.
pub(super) const fn has_radix(r: usize) -> bool {
    has_butterfly(r) || has_rader(r) || direct_slot(r).is_some()
}

/// Primes whose length N - 1 has no split. They use the direct kernel.
pub(super) const DIRECT: [usize; 8] = {
    let mut primes = [1; 8];
    let (mut n, mut count) = (37, 0);
    while n <= crate::MAX_LEN {
        if crate::factors::is_prime(n) && !has_rader(n) {
            primes[count] = n;
            count += 1;
        }
        n += 2;
    }
    primes
};

pub(super) const fn direct_slot(r: usize) -> Option<usize> {
    let mut slot = 0;
    while slot < DIRECT.len() {
        if r > 1 && DIRECT[slot] == r {
            return Some(slot);
        }
        slot += 1;
    }
    None
}

/// Storage that is written before it is read. Clearing it would cost a call to
/// `memset` in every pass, which short transforms notice.
pub(super) type Work<V, const D: usize> = [MaybeUninit<V>; D];

/// # Safety
/// Every element must have been written.
#[inline(always)]
pub(super) unsafe fn written<V, const D: usize>(work: &Work<V, D>) -> &[V; D] {
    // SAFETY: MaybeUninit<V> has the layout of V, and the caller wrote it all.
    unsafe { &*core::ptr::from_ref(work).cast() }
}

/// Where a kernel reads its inputs and writes its bins. Kernels finish reading
/// before they write, so both ends can share storage. Applying the caller's
/// loads, twiddles and stores here avoids copying each column twice.
pub(super) trait Port<V> {
    fn read(&self, i: usize) -> V;
    fn write(&mut self, k: usize, v: V);
}

impl<V: Copy, const D: usize> Port<V> for [V; D] {
    #[inline(always)]
    fn read(&self, i: usize) -> V {
        self[i]
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        self[k] = v;
    }
}

/// One D-point transform per SIMD lane. `work` holds values between stages.
///
/// # Safety
/// `run` must write every bin from 0 to D - 1.
pub(super) unsafe trait Kernel: MixedValue {
    fn run<const D: usize, const INV: bool, IO: Port<Self>>(io: &mut IO, work: &mut Work<Self, D>);
}

// Twiddles inside a kernel. Borrow tables only where the scalar is concrete.
// In generic code `&const { TABLE }` is a temporary, and LLVM may copy the
// whole table to the stack on every call.
trait Stages<const D: usize>: FftRoots<D> + 'static {
    fn stage<const S: usize, const R: usize, const INV: bool>() -> &'static [[Complex<Self>; R]; S];
}

// Rows u of w^(u * j) for a stage that joins R transforms of length S.
struct Roots<T, const D: usize, const S: usize, const R: usize, const INV: bool>(
    core::marker::PhantomData<T>,
);
impl<T: FftRoots<D>, const D: usize, const S: usize, const R: usize, const INV: bool>
    Roots<T, D, S, R, INV>
{
    const TABLE: [[Complex<T>; R]; S] = {
        let mut table = [[T::VALUES[0]; R]; S];
        let mut u = 0;
        while u < S {
            let mut j = 0;
            while j < R {
                let k = u * j * (D / (S * R));
                table[u][j] = T::VALUES[if INV { k } else { (D - k) % D }];
                j += 1;
            }
            u += 1;
        }
        table
    };
}

// Join R transforms of length S at bin u. Bin zero needs no twiddles.
#[inline(always)]
fn join<
    V: MixedValue<Scalar: Stages<D>>,
    const D: usize,
    const INV: bool,
    const S: usize,
    const R: usize,
>(
    u: usize,
    read: impl Fn(usize) -> V,
) -> [V; R] {
    if u == 0 {
        return butterfly::<_, D, INV, R, _>(read);
    }
    let table = V::Scalar::stage::<S, R, INV>();
    let roots = &table[u];
    butterfly::<_, D, INV, R, _>(
        #[inline(always)]
        |j| {
            let x = read(j);
            if j == 0 {
                x
            } else {
                x.mul_root(roots[j])
            }
        },
    )
}

// Iterate over bins by reference throughout. Consuming a long array by value
// makes LLVM copy the iterator with overlapping stores, which stalls.
#[inline(always)]
fn one<V: MixedValue<Scalar: Stages<D>>, const D: usize, const INV: bool>(io: &mut impl Port<V>) {
    let bins = butterfly::<_, D, INV, D, _>(
        #[inline(always)]
        |i| io.read(i),
    );
    for (k, &v) in bins.iter().enumerate() {
        io.write(k, v);
    }
}

// A named function, because LLVM outlines a closure that several lengths share.
// Every column would then pass through memory.
#[inline(always)]
fn whole<V: MixedValue<Scalar: Stages<D>>, const D: usize, const INV: bool, IO: Port<V>>(
    io: &mut IO,
    _: &mut Work<V, D>,
) {
    one::<_, D, INV>(io);
}

/// Decimation in time with D = P * Q.
#[inline(always)]
fn two<
    V: MixedValue<Scalar: Stages<D>>,
    const D: usize,
    const INV: bool,
    const P: usize,
    const Q: usize,
>(
    io: &mut impl Port<V>,
    work: &mut Work<V, D>,
) {
    const { assert!(P * Q == D) }
    let rows = work.as_chunks_mut::<P>().0;
    for (j, row) in rows.iter_mut().enumerate() {
        row.write_copy_of_slice(&butterfly::<_, D, INV, P, _>(
            #[inline(always)]
            |i| io.read(i * Q + j),
        ));
    }
    // Each bin u takes one value from every row.
    #[allow(clippy::needless_range_loop)]
    for u in 0..P {
        let bins = join::<_, D, INV, P, Q>(
            u,
            #[inline(always)]
            // SAFETY: The loop above wrote all Q rows, since P * Q == D.
            |j| unsafe { rows[j][u].assume_init() },
        );
        for (v, &x) in bins.iter().enumerate() {
            io.write(v * P + u, x);
        }
    }
}

// Read Rader's inputs in the scalar planner's order and keep its bins.
struct Permuted<'a, IO, V, const M: usize> {
    outer: &'a IO,
    powers: &'a [usize; M],
    inner: Work<V, M>,
}
impl<V: Copy, IO: Port<V>, const M: usize> Port<V> for Permuted<'_, IO, V, M> {
    #[inline(always)]
    fn read(&self, i: usize) -> V {
        self.outer.read(self.powers[i])
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        self.inner[k].write(v);
    }
}

// Reuse the scalar planner's exact permutation and normalized spectrum.
#[inline(always)]
fn prime<
    V: MixedValue<Scalar: Stages<M>>,
    const D: usize,
    const INV: bool,
    const M: usize,
    const P: usize,
    const Q: usize,
>(
    io: &mut impl Port<V>,
    work: &mut Work<V, D>,
) {
    const {
        assert!(D == M + 1 && Rader::<D, INV>::POWERS[1] != 0);
    }
    let work = work.first_chunk_mut::<M>().unwrap();
    let powers = Rader::<D, INV>::POWERS.first_chunk::<M>().unwrap();
    let dc = io.read(0);
    let mut port = Permuted {
        outer: &*io,
        powers,
        inner: [MaybeUninit::uninit(); M],
    };
    two::<_, M, false, P, Q>(&mut port, work);
    // SAFETY: `two` writes all M bins.
    let mut inner = *unsafe { written(&port.inner) };
    let sum = dc.add(inner[0]);
    for (v, w) in inner.iter_mut().zip(&Rader::<D, INV>::NORMALIZED) {
        *v = v.mul_root(Complex::new(
            V::Scalar::from_f64(w.re),
            V::Scalar::from_f64(w.im),
        ));
    }
    two::<_, M, true, P, Q>(&mut inner, work);
    io.write(0, sum);
    for (j, &v) in inner.iter().enumerate() {
        io.write(powers[(M - j) % M], dc.add(v));
    }
}

// Cosines and sines at g^i for i in 0..D - 1.
struct Powers<T, const D: usize>(core::marker::PhantomData<T>);
impl<T: FftRoots<D>, const D: usize> Powers<T, D> {
    const TABLE: [[T; 2]; D] = {
        let mut table = [[T::ROOT_IM[0]; 2]; D];
        let mut i = 0;
        while i + 1 < D {
            let k = Rader::<D, false>::POWERS[i];
            table[i] = [T::ROOT_RE[k], T::ROOT_IM[k]];
            i += 1;
        }
        table
    };
}

/// Symmetric sums over pairs taken in the order of a primitive root, as in
/// `kernels::cyclic`, but with one transform per lane.
#[inline(always)]
fn direct<V: MixedValue, const D: usize, const INV: bool>(
    io: &mut impl Port<V>,
    work: &mut Work<V, D>,
    powers: &[usize],
    roots: &[[V::Scalar; 2]],
) {
    // Bins that share a pass over the samples. Each needs four accumulators.
    const BINS: usize = if cfg!(target_arch = "aarch64") { 4 } else { 3 };
    let half = D / 2;
    // One check here removes those in the loops.
    assert!(powers.len() == D && roots.len() == D);
    let first = io.read(0);
    let mut dc = first;
    let (sums, diffs) = work[..2 * half].split_at_mut(half);
    for (i, (sum, diff)) in sums.iter_mut().zip(&mut *diffs).enumerate() {
        let (a, b) = (io.read(powers[i]), io.read(powers[i + half]));
        dc = dc.add(*sum.write(a.add(b)));
        diff.write(a.sub(b));
    }
    // SAFETY: The loop above wrote both halves.
    let (sums, diffs) = unsafe { (sums.assume_init_ref(), diffs.assume_init_ref()) };
    io.write(0, dc);
    let mut k = 0;
    while k < half {
        // The last group can repeat bins.
        let base = k.min(half - BINS);
        let mut even = [first; BINS];
        let mut odd = [first.sub(first); BINS];
        for (i, (&sum, &diff)) in sums.iter().zip(diffs).enumerate() {
            for b in 0..BINS {
                let at = i + base + b;
                let [cos, sin] = roots[at];
                even[b] = sum.mul_add(cos, even[b]);
                odd[b] = diff.mul_add(sin, odd[b]);
            }
        }
        for b in 0..BINS {
            let odd = odd[b].turn::<INV>();
            io.write(powers[base + b], even[b].add(odd));
            io.write(powers[base + b + half], even[b].sub(odd));
        }
        k += BINS;
    }
}

// Every slot of RADER_PLANS. Stable Rust needs literals to index it in a
// const argument.
macro_rules! with_rader_slots {
    ($visit:ident $($args:tt)*) => {
        $visit!([0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23
                 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44
                 45 46 47] [0 1 2 3 4 5 6 7] $($args)*)
    };
}
pub(super) use with_rader_slots;

// Select before monomorphization, so only the chosen kernel is instantiated.
macro_rules! select {
    ([$($slot:literal)*] [$($direct:literal)*] $whole:literal) => {
        const {
            let f: fn(&mut IO, &mut Work<Self, D>) = if D == 16 {
                if $whole {
                    two::<_, D, INV, 4, 4>
                } else {
                    two::<_, D, INV, 2, 8>
                }
            } else if has_butterfly(D) {
                whole::<_, D, INV, IO>
            } else if let Some(slot) = direct_slot(D) {
                match slot {
                    $($direct => |io, work| {
                        // The same length as D, but known to be prime.
                        const P: usize = DIRECT[$direct];
                        let powers = const { &Rader::<P, false>::POWERS };
                        let roots = const { &Powers::<Self::Scalar, P>::TABLE };
                        direct::<_, D, INV>(io, work, powers, roots)
                    },)*
                    _ => unreachable!(),
                }
            } else {
                match RADER_PLANS.slot[D] {
                    $($slot => prime::<
                        _,
                        D,
                        INV,
                        { RADER_PLANS.inner[$slot] },
                        { factor($slot, false) },
                        { factor($slot, true) },
                    >,)*
                    _ => panic!("missing radix kernel"),
                }
            };
            f
        }
    };
}

macro_rules! implement {
    ($t:ty, $value:ty, $whole:literal) => {
        // The scalar is concrete, since Rader needs roots of other lengths.
        // SAFETY: `one`, `two`, `prime` and `direct` write each bin once or more.
        unsafe impl Kernel for $value {
            #[inline(always)]
            fn run<const D: usize, const INV: bool, IO: Port<Self>>(
                io: &mut IO,
                work: &mut Work<Self, D>,
            ) {
                with_rader_slots!(select $whole)(io, work)
            }
        }
    };
}
// Split values fill two registers each, so radix 16 goes through memory.
implement!(f32, Pack<f32, <f32 as FftScalar>::Simd>, false);
implement!(f64, Pack<f64, <f64 as FftScalar>::Simd>, false);
#[cfg(all(
    target_arch = "x86_64",
    target_feature = "avx",
    not(feature = "simd-audit-sse2")
))]
mod interleaved {
    use super::super::x86::Interleaved;
    use super::*;
    implement!(f32, Interleaved<f32>, true);
    implement!(f64, Interleaved<f64>, true);
}

macro_rules! stages {
    ($t:ty) => {
        impl<const D: usize> Stages<D> for $t {
            #[inline(always)]
            fn stage<const S: usize, const R: usize, const INV: bool>(
            ) -> &'static [[Complex<Self>; R]; S] {
                const { &Roots::<$t, D, S, R, INV>::TABLE }
            }
        }
    };
}
stages!(f32);
stages!(f64);
