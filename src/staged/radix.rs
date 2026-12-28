//! One short transform in every SIMD lane.
use super::lanes::StageVector;
use crate::butterflies::{butterfly, has_butterfly, unrolled};
use crate::factors::{Below, is_prime};
use crate::primes::Rader;
use crate::simd::ComplexVector;
use crate::statics::Statics;
use crate::with_const::with_const;
use crate::{Complex, FftRoots, FftScalar};
use core::mem::MaybeUninit;

pub(super) const fn has_radix(r: usize) -> bool {
    has_butterfly(r) || (r <= crate::MAX_TUNED_LEN && is_prime(r))
}

/// If (r - 1) / 2 is prime too, as for 47 and 59, Rader needs a butterfly of that
/// length, and the direct sum takes up to a third less time.
pub(super) const fn has_rader(r: usize) -> bool {
    r > 2
        && r <= crate::MAX_TUNED_LEN
        && is_prime(r)
        && !is_prime(r / 2)
        && factor_pair(r - 1).is_some()
}

// The most even split into two butterflies. On x86 the larger one runs first.
const fn factor_pair(n: usize) -> Option<(usize, usize)> {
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

/// Storage that is written before it is read. Clearing it would be slow.
pub(super) type Work<V, const R: usize> = [MaybeUninit<V>; R];

/// # Safety
/// Every element must have been written.
#[inline(always)]
pub(super) unsafe fn written<V, const R: usize>(work: &Work<V, R>) -> &[V; R] {
    // SAFETY: MaybeUninit<V> has the layout of V, and the caller wrote it all.
    unsafe { &*core::ptr::from_ref(work).cast() }
}

/// Where a kernel reads its inputs and writes its bins. Kernels finish reading
/// before they write, so both can share storage.
pub(super) trait Port<V> {
    fn read(&self, i: usize) -> V;
    fn write(&mut self, k: usize, v: V);
}

impl<V: Copy, const R: usize> Port<V> for [V; R] {
    #[inline(always)]
    fn read(&self, i: usize) -> V {
        self[i]
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        self[k] = v;
    }
}

/// One R-point transform per SIMD lane, which writes every bin. `work` holds values
/// between stages.
#[inline(always)]
pub(super) fn radix_transform<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    IO: Port<V>,
>(
    io: &mut IO,
    work: &mut Work<V, R>,
) {
    let run: fn(&mut IO, &mut Work<V, R>) = const {
        assert!(has_radix(R));
        if R == 16 && V::SPLIT {
            // Split values take two registers each.
            two_stage::<_, R, INVERSE, 2, 8>
        } else if R == 16 {
            two_stage::<_, R, INVERSE, 4, 4>
        } else if has_butterfly(R) {
            whole_butterfly::<_, R, INVERSE, IO>
        } else if !has_rader(R) {
            |io, work| {
                cyclic::<_, R, INVERSE>(io, work, &Rader::<R, false>::POWERS, T::powers::<R>())
            }
        } else {
            with_const!(const P = R; rader::<
                _,
                R,
                INVERSE,
                { P - 1 },
                { rader_factor_pair(P).0 },
                { rader_factor_pair(P).1 },
            >)
        }
    };
    run(io, work)
}

// A named function, because LLVM would not inline a closure.
#[inline(always)]
fn whole_butterfly<V: ComplexVector, const R: usize, const INVERSE: bool, IO: Port<V>>(
    io: &mut IO,
    _: &mut Work<V, R>,
) {
    single_stage::<_, R, INVERSE>(io);
}

// Iterates by reference, because LLVM copies long arrays taken by value.
#[inline(always)]
fn single_stage<V: ComplexVector, const R: usize, const INVERSE: bool>(io: &mut impl Port<V>) {
    let bins = butterfly::<_, R, INVERSE, R>(unrolled(|i| io.read(i)));
    for (k, &v) in bins.iter().enumerate() {
        io.write(k, v);
    }
}

/// Two stages, with R = P * Q.
#[inline(always)]
fn two_stage<
    V: ComplexVector,
    const R: usize,
    const INVERSE: bool,
    const P: usize,
    const Q: usize,
>(
    io: &mut impl Port<V>,
    work: &mut Work<V, R>,
) {
    let values = columns::<_, R, INVERSE, P, Q>(work, |i| io.read(i));
    rows::<_, R, INVERSE, P, Q>(values, |k, x| io.write(k, x));
}

#[inline(always)]
fn columns<
    V: ComplexVector,
    const R: usize,
    const INVERSE: bool,
    const P: usize,
    const Q: usize,
>(
    work: &mut Work<V, R>,
    read: impl Fn(usize) -> V,
) -> &[V; R] {
    const { assert!(P * Q == R) }
    for (j, row) in work.as_chunks_mut::<P>().0.iter_mut().enumerate() {
        row.write_copy_of_slice(&butterfly::<_, R, INVERSE, P>(unrolled(|i| {
            read(i * Q + j)
        })));
    }
    // SAFETY: Each of the Q columns wrote P values, and P * Q == R.
    unsafe { written(work) }
}

#[inline(always)]
fn rows<V: ComplexVector, const R: usize, const INVERSE: bool, const P: usize, const Q: usize>(
    values: &[V; R],
    mut write: impl FnMut(usize, V),
) {
    const { assert!(P * Q == R) }
    for u in 0..P {
        let bins = join::<_, R, INVERSE, P, Q>(u, |j| values[j * P + u]);
        for (v, &x) in bins.iter().enumerate() {
            write(v * P + u, x);
        }
    }
}

// Join Q transforms of length P at bin u.
#[inline(always)]
fn join<V: ComplexVector, const R: usize, const INVERSE: bool, const P: usize, const Q: usize>(
    u: usize,
    read: impl Fn(usize) -> V,
) -> [V; Q] {
    if u == 0 {
        butterfly::<_, R, INVERSE, Q>(unrolled(read))
    } else {
        let table = V::Scalar::stage_roots::<R, INVERSE, P, Q>();
        let roots = &table[u];
        butterfly::<_, R, INVERSE, Q>(unrolled(|j| {
            let x = read(j);
            if j == 0 { x } else { x.mul_root(roots[j]) }
        }))
    }
}

/// Rows u of w^(u * j), to join Q transforms of length P.
pub(crate) const fn stage_roots<
    T: FftScalar,
    const R: usize,
    const INVERSE: bool,
    const P: usize,
    const Q: usize,
>() -> [[Complex<T>; Q]; P] {
    let values = &<T as FftRoots<R>>::VALUES;
    let mut table = [[values[0]; Q]; P];
    let mut u = 0;
    while u < P {
        let mut j = 0;
        while j < Q {
            let k = u * j * (R / (P * Q));
            table[u][j] = values[if INVERSE { k } else { (R - k) % R }];
            j += 1;
        }
        u += 1;
    }
    table
}

#[inline(always)]
fn rader<
    V: ComplexVector,
    const R: usize,
    const INVERSE: bool,
    const M: usize,
    const P: usize,
    const Q: usize,
>(
    io: &mut impl Port<V>,
    work: &mut Work<V, R>,
) {
    const {
        assert!(R == M + 1 && Rader::<R, INVERSE>::POWERS[1].get() != 0);
    }
    let work = work.first_chunk_mut::<M>().unwrap();
    let powers = Rader::<R, INVERSE>::POWERS.first_chunk::<M>().unwrap();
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
    let spectrum = V::Scalar::rader_spectrum::<R, M, INVERSE>();
    // Adding the first sample at frequency zero reaches every output.
    let values = columns::<_, M, false, P, Q>(work, |i| {
        let x = inner[i].mul_root(spectrum[i]);
        if i == 0 { x + dc } else { x }
    });
    io.write(0, dc + inner[0]);
    // A second forward FFT gives the reversed order required by Rader.
    rows::<_, M, false, P, Q>(values, |k, x| io.write(powers[k].get(), x));
}

// The two factors of Rader's inner length.
const fn rader_factor_pair(p: usize) -> (usize, usize) {
    match factor_pair(p - 1) {
        Some(factors) => factors,
        None => (1, 1),
    }
}

// Cosines and sines at g^i for i in 0..R - 1.
pub(crate) struct Powers<T, const R: usize>(core::marker::PhantomData<T>);
impl<T: FftScalar, const R: usize> Powers<T, R> {
    pub(crate) const TABLE: [[T; 2]; R] = {
        let mut table = [[<T as FftRoots<R>>::VALUES[0].im; 2]; R];
        let mut i = 0;
        while i + 1 < R {
            let k = Rader::<R, false>::POWERS[i].get();
            let root = <T as FftRoots<R>>::VALUES[k];
            table[i] = [root.re, root.im];
            i += 1;
        }
        table
    };
}

/// `primes::cyclic` with one transform per lane.
#[inline(always)]
fn cyclic<V: ComplexVector, const R: usize, const INVERSE: bool>(
    io: &mut impl Port<V>,
    work: &mut Work<V, R>,
    powers: &[Below<R>],
    roots: &[[V::Scalar; 2]],
) {
    // Bins per pass over the samples. Each needs four registers.
    use crate::tuning::PRIME_GROUPS as BINS;
    let half = R / 2;
    assert!(powers.len() == R && roots.len() == R);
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
            let odd = odd[b].turn::<INVERSE>();
            io.write(powers[base + b].get(), even[b] + odd);
            io.write(powers[base + b + half].get(), even[b] - odd);
        }
        k += BINS;
    }
}
