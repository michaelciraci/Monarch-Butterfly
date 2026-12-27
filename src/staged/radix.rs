//! One short transform in every SIMD lane.
use super::lanes::StageVector;
use crate::butterflies::{has_butterfly, inlined_butterfly as butterfly};
use crate::factors::{Below, is_prime};
use crate::primes::Rader;
use crate::simd::ComplexVector;
use crate::statics::Statics;
use crate::with_const::with_const;
use crate::{Complex, FftRoots, FftScalar};
use core::mem::MaybeUninit;

// The most even split into two butterflies. On x86 the larger one runs first.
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

pub(super) const fn has_rader(r: usize) -> bool {
    r > 2 && r <= crate::MAX_LEN && is_prime(r) && split(r - 1).is_some()
}

/// Primes without a split of N - 1.
const fn uses_direct(r: usize) -> bool {
    r >= 37 && r <= crate::MAX_LEN && is_prime(r) && !has_rader(r)
}

pub(super) const fn has_radix(r: usize) -> bool {
    has_butterfly(r) || has_rader(r) || uses_direct(r)
}

/// Storage that is written before it is read. Clearing it would be slow.
pub(super) type Work<V, const D: usize> = [MaybeUninit<V>; D];

/// # Safety
/// Every element must have been written.
#[inline(always)]
pub(super) unsafe fn written<V, const D: usize>(work: &Work<V, D>) -> &[V; D] {
    // SAFETY: MaybeUninit<V> has the layout of V, and the caller wrote it all.
    unsafe { &*core::ptr::from_ref(work).cast() }
}

/// Where a kernel reads its inputs and writes its bins. Kernels finish reading
/// before they write, so both can share storage.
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

/// Rows u of w^(u * j), to join R transforms of length S.
pub(crate) const fn stage_roots<
    T: FftScalar,
    const D: usize,
    const INV: bool,
    const S: usize,
    const R: usize,
>() -> [[Complex<T>; R]; S] {
    let values = &<T as FftRoots<D>>::VALUES;
    let mut table = [[values[0]; R]; S];
    let mut u = 0;
    while u < S {
        let mut j = 0;
        while j < R {
            let k = u * j * (D / (S * R));
            table[u][j] = values[if INV { k } else { (D - k) % D }];
            j += 1;
        }
        u += 1;
    }
    table
}

// Join R transforms of length S at bin u.
#[inline(always)]
fn join<V: ComplexVector, const D: usize, const INV: bool, const S: usize, const R: usize>(
    u: usize,
    read: impl Fn(usize) -> V,
) -> [V; R] {
    if u == 0 {
        return butterfly::<_, D, INV, R, _>(read);
    }
    let table = V::Scalar::stage_roots::<D, INV, S, R>();
    let roots = &table[u];
    butterfly::<_, D, INV, R, _>(
        #[inline(always)]
        |j| {
            let x = read(j);
            if j == 0 { x } else { x.mul_root(roots[j]) }
        },
    )
}

// Iterates by reference, because LLVM copies long arrays taken by value.
#[inline(always)]
fn one<V: ComplexVector, const D: usize, const INV: bool>(io: &mut impl Port<V>) {
    let bins = butterfly::<_, D, INV, D, _>(
        #[inline(always)]
        |i| io.read(i),
    );
    for (k, &v) in bins.iter().enumerate() {
        io.write(k, v);
    }
}

// A named function, because LLVM would not inline a closure.
#[inline(always)]
fn whole<V: ComplexVector, const D: usize, const INV: bool, IO: Port<V>>(
    io: &mut IO,
    _: &mut Work<V, D>,
) {
    one::<_, D, INV>(io);
}

/// Two stages, with D = P * Q.
#[inline(always)]
fn two<V: ComplexVector, const D: usize, const INV: bool, const P: usize, const Q: usize>(
    io: &mut impl Port<V>,
    work: &mut Work<V, D>,
) {
    let values = columns::<_, D, INV, P, Q>(work, |i| io.read(i));
    rows::<_, D, INV, P, Q>(values, |k, x| io.write(k, x));
}

#[inline(always)]
fn columns<V: ComplexVector, const D: usize, const INV: bool, const P: usize, const Q: usize>(
    work: &mut Work<V, D>,
    read: impl Fn(usize) -> V,
) -> &[V; D] {
    const { assert!(P * Q == D) }
    for (j, row) in work.as_chunks_mut::<P>().0.iter_mut().enumerate() {
        row.write_copy_of_slice(&butterfly::<_, D, INV, P, _>(
            #[inline(always)]
            |i| read(i * Q + j),
        ));
    }
    // SAFETY: Each of the Q columns wrote P values, and P * Q == D.
    unsafe { written(work) }
}

#[inline(always)]
fn rows<V: ComplexVector, const D: usize, const INV: bool, const P: usize, const Q: usize>(
    values: &[V; D],
    mut write: impl FnMut(usize, V),
) {
    const { assert!(P * Q == D) }
    for u in 0..P {
        let bins = join::<_, D, INV, P, Q>(
            u,
            #[inline(always)]
            |j| values[j * P + u],
        );
        for (v, &x) in bins.iter().enumerate() {
            write(v * P + u, x);
        }
    }
}

#[inline(always)]
fn prime<
    V: ComplexVector,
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
        assert!(D == M + 1 && Rader::<D, INV>::POWERS[1].get() != 0);
    }
    let work = work.first_chunk_mut::<M>().unwrap();
    let powers = Rader::<D, INV>::POWERS.first_chunk::<M>().unwrap();
    let dc = io.read(0);

    // Read the first FFT in generator order.
    let values = columns::<_, M, false, P, Q>(work, |i| io.read(powers[i].get()));
    let mut inner = [MaybeUninit::uninit(); M];
    rows::<_, M, false, P, Q>(values, |k, x| {
        inner[k].write(x);
    });
    // SAFETY: `rows` wrote every bin.
    let inner = unsafe { written(&inner) };

    // Multiply by the spectrum as the second FFT reads each bin.
    let spectrum = V::Scalar::rader_spectrum::<D, M, INV>();
    // Adding the first sample at frequency zero reaches every output.
    let values = columns::<_, M, false, P, Q>(work, |i| {
        let x = inner[i].mul_root(spectrum[i]);
        if i == 0 { x + dc } else { x }
    });
    io.write(0, dc + inner[0]);
    // A second forward FFT gives the reversed order required by Rader.
    rows::<_, M, false, P, Q>(values, |k, x| io.write(powers[k].get(), x));
}

// Cosines and sines at g^i for i in 0..D - 1.
pub(crate) struct Powers<T, const D: usize>(core::marker::PhantomData<T>);
impl<T: FftScalar, const D: usize> Powers<T, D> {
    pub(crate) const TABLE: [[T; 2]; D] = {
        let mut table = [[<T as FftRoots<D>>::VALUES[0].im; 2]; D];
        let mut i = 0;
        while i + 1 < D {
            let k = Rader::<D, false>::POWERS[i].get();
            let root = <T as FftRoots<D>>::VALUES[k];
            table[i] = [root.re, root.im];
            i += 1;
        }
        table
    };
}

/// `primes::cyclic` with one transform per lane.
#[inline(always)]
fn direct<V: ComplexVector, const D: usize, const INV: bool>(
    io: &mut impl Port<V>,
    work: &mut Work<V, D>,
    powers: &[Below<D>],
    roots: &[[V::Scalar; 2]],
) {
    // Bins per pass over the samples. Each needs four registers.
    use crate::tuning::PRIME_GROUPS as BINS;
    let half = D / 2;
    assert!(powers.len() == D && roots.len() == D);
    let first = io.read(0);
    let mut dc = first;
    let (sums, diffs) = work[..2 * half].split_at_mut(half);
    for (i, (sum, diff)) in sums.iter_mut().zip(&mut *diffs).enumerate() {
        let (a, b) = (io.read(powers[i].get()), io.read(powers[i + half].get()));
        dc = dc + *sum.write(a + b);
        diff.write(a - b);
    }
    // SAFETY: The loop above wrote both halves.
    let (sums, diffs) = unsafe { (sums.assume_init_ref(), diffs.assume_init_ref()) };
    io.write(0, dc);
    let mut k = 0;
    while k < half {
        // The last group can repeat bins.
        let base = k.min(half - BINS);
        let mut even = [first; BINS];
        let mut odd = [first.scaled(num_traits::Zero::zero()); BINS];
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
            io.write(powers[base + b].get(), even[b] + odd);
            io.write(powers[base + b + half].get(), even[b] - odd);
        }
        k += BINS;
    }
}

// The two factors of Rader's inner length.
const fn rader_split(p: usize) -> (usize, usize) {
    match split(p - 1) {
        Some(factors) => factors,
        None => (1, 1),
    }
}

/// One D-point transform per SIMD lane, which writes every bin. `work` holds values
/// between stages.
#[inline(always)]
pub(super) fn run<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const D: usize,
    const INV: bool,
    IO: Port<V>,
>(
    io: &mut IO,
    work: &mut Work<V, D>,
) {
    let run: fn(&mut IO, &mut Work<V, D>) = const {
        if D == 16 && V::SPLIT {
            // Split values take two registers each.
            two::<_, D, INV, 2, 8>
        } else if D == 16 {
            two::<_, D, INV, 4, 4>
        } else if has_butterfly(D) {
            whole::<_, D, INV, IO>
        } else if uses_direct(D) {
            |io, work| direct::<_, D, INV>(io, work, &Rader::<D, false>::POWERS, T::powers::<D>())
        } else {
            with_const!(const P = D; prime::<
                _,
                D,
                INV,
                { P - 1 },
                { rader_split(P).0 },
                { rader_split(P).1 },
            >)
        }
    };
    run(io, work)
}
