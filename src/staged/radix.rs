//! One short transform in every SIMD lane.
use crate::butterflies::{Butterfly, has_butterfly, unrolled};
use crate::factors::is_prime;
use crate::primes::Rader;
use crate::simd::ComplexVector;
use crate::statics::Statics;
use crate::with_const::with_const;
use crate::{Complex, FftRoots, FftScalar};
use core::marker::PhantomData;
use core::mem::MaybeUninit;

/// Whether `Radix::run` can handle this radix in one pass.
pub(super) const fn supports_single_pass(r: usize) -> bool {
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
            best = if crate::simd::ARM {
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
    // SAFETY: The caller initialized all R elements.
    unsafe { work.assume_init_ref() }.first_chunk().unwrap()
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

pub(super) struct Radix<V, const R: usize, const INVERSE: bool>(PhantomData<V>);

impl<V: ComplexVector, const R: usize, const INVERSE: bool> Radix<V, R, INVERSE> {
    /// Writes every bin. `work` holds values between stages.
    #[inline(always)]
    pub(super) fn run<IO: Port<V>>(io: &mut IO, work: &mut Work<V, R>) {
        let run: fn(&mut IO, &mut Work<V, R>) = const {
            assert!(supports_single_pass(R));
            if R == 16 && V::ONE_LANE {
                Self::butterfly
            } else if R == 16 && V::SPLIT {
                // Split values take two registers each.
                Self::two_stage::<2, 8>
            } else if R == 16 {
                Self::two_stage::<4, 4>
            } else if has_butterfly(R) {
                Self::butterfly
            } else if !has_rader(R) {
                with_const!(const N = R; Self::cyclic::<
                    { N / 2 },
                    { crate::tuning::cyclic_tail(N / 2) },
                >)
            } else {
                with_const!(const P = R; Self::rader::<
                    { P - 1 },
                    { rader_factor_pair(P).0 },
                    { rader_factor_pair(P).1 },
                >)
            }
        };
        run(io, work)
    }

    // Iterates by reference, because LLVM copies long arrays taken by value.
    #[inline(always)]
    fn butterfly(io: &mut impl Port<V>, _: &mut Work<V, R>) {
        let bins = Butterfly::<_, R, INVERSE>::run::<R>(unrolled(|i| io.read(i)));
        for (k, &v) in bins.iter().enumerate() {
            io.write(k, v);
        }
    }

    /// Two stages, with R = P * Q.
    #[inline(always)]
    fn two_stage<const P: usize, const Q: usize>(io: &mut impl Port<V>, work: &mut Work<V, R>) {
        let values = Self::columns::<P, Q>(work, |i| io.read(i));
        for u in 0..P {
            let bins = if u == 0 {
                Self::join::<P, Q, true>(values, u)
            } else {
                Self::join::<P, Q, false>(values, u)
            };
            for (v, &x) in bins.iter().enumerate() {
                io.write(v * P + u, x);
            }
        }
    }

    /// The first stage: Q transforms of length P.
    #[inline(always)]
    fn columns<const P: usize, const Q: usize>(
        work: &mut Work<V, R>,
        read: impl Fn(usize) -> V,
    ) -> &[V; R] {
        const { assert!(P * Q == R) }
        for (j, row) in work.as_chunks_mut::<P>().0.iter_mut().enumerate() {
            row.write_copy_of_slice(&Butterfly::<_, R, INVERSE>::run::<P>(unrolled(|i| {
                read(i * Q + j)
            })));
        }
        // SAFETY: Each of the Q columns wrote P values, and P * Q == R.
        unsafe { written(work) }
    }

    /// The second stage, which writes every bin.
    #[inline(always)]
    fn join_all<const P: usize, const Q: usize>(values: &[V; R], mut write: impl FnMut(usize, V)) {
        // At u = 0 every twiddle factor is one.
        let first = Self::join::<P, Q, true>(values, 0);
        for (v, &x) in first.iter().enumerate() {
            write(v * P, x);
        }
        for u in 1..P {
            let bins = Self::join::<P, Q, false>(values, u);
            for (v, &x) in bins.iter().enumerate() {
                write(v * P + u, x);
            }
        }
    }

    // Join Q transforms of length P at bin u. Result v is bin v * P + u.
    #[inline(always)]
    fn join<const P: usize, const Q: usize, const FIRST: bool>(
        values: &[V; R],
        u: usize,
    ) -> [V; Q] {
        debug_assert_eq!(FIRST, u == 0);
        if FIRST {
            Butterfly::<_, R, INVERSE>::run::<Q>(unrolled(|j| values[j * P]))
        } else {
            let table = V::Scalar::stage_roots::<R, INVERSE, P, Q>();
            let roots = &table[u];
            Butterfly::<_, R, INVERSE>::run::<Q>(unrolled(|j| {
                let x = values[j * P + u];
                if j == 0 { x } else { x.mul_root(roots[j]) }
            }))
        }
    }

    /// Rader's algorithm, with M = R - 1 = P * Q.
    #[inline(always)]
    fn rader<const M: usize, const P: usize, const Q: usize>(
        io: &mut impl Port<V>,
        work: &mut Work<V, R>,
    ) {
        const {
            assert!(R == M + 1);
            assert!(Rader::<R, INVERSE>::POWERS[1].get() != 0);
        }
        let work = work.first_chunk_mut::<M>().unwrap();
        let powers = Rader::<R, INVERSE>::POWERS.first_chunk::<M>().unwrap();
        let dc = io.read(0);

        // Read the first FFT in generator order.
        let values = Radix::<V, M, false>::columns::<P, Q>(work, |i| io.read(powers[i].get()));
        let mut inner = [MaybeUninit::uninit(); M];
        Radix::<V, M, false>::join_all::<P, Q>(values, |k, x| {
            inner[k].write(x);
        });
        // SAFETY: Each of the P joins wrote Q bins, and P * Q == M.
        let inner = unsafe { written(&inner) };

        // Multiply by the spectrum as the second FFT reads each bin.
        let spectrum = V::Scalar::rader_spectrum::<R, M, INVERSE>();
        // Adding the first sample at frequency zero reaches every output.
        let values = Radix::<V, M, false>::columns::<P, Q>(work, |i| {
            let x = inner[i].mul_root(spectrum[i]);
            if i == 0 { x + dc } else { x }
        });
        io.write(0, dc + inner[0]);
        // A second forward FFT gives the reversed order required by Rader.
        Radix::<V, M, false>::join_all::<P, Q>(values, |k, x| io.write(powers[k].get(), x));
    }

    /// `primes::cyclic` with one transform per lane.
    #[inline(always)]
    fn cyclic<const HALF: usize, const TAIL: usize>(io: &mut impl Port<V>, work: &mut Work<V, R>) {
        // Bins per pass over the samples. Each needs four registers.
        use crate::tuning::PRIME_GROUPS as BINS;
        const {
            assert!(R == 2 * HALF + 1 && HALF >= BINS);
            assert!(TAIL == 0 || TAIL == HALF % BINS);
        }
        let powers = &Rader::<R, false>::POWERS;
        let first = io.read(0);
        let mut dc = first;
        let (sums, rest) = work.split_first_chunk_mut::<HALF>().unwrap();
        let diffs = rest.first_chunk_mut::<HALF>().unwrap();
        for (i, (sum, diff)) in sums.iter_mut().zip(&mut *diffs).enumerate() {
            let (a, b) = (io.read(powers[i].get()), io.read(powers[i + HALF].get()));
            dc = dc + *sum.write(a + b);
            diff.write(a - b);
        }
        // SAFETY: The loop above wrote both halves.
        let (sums, diffs) = unsafe { (written(sums), written(diffs)) };
        io.write(0, dc);

        if TAIL == 0 {
            for k in (0..HALF).step_by(BINS) {
                // The last group can repeat bins.
                let base = k.min(HALF - BINS);
                Self::cyclic_group::<HALF, BINS>(io, first, sums, diffs, base);
            }
        } else {
            for base in (0..HALF - TAIL).step_by(BINS) {
                Self::cyclic_group::<HALF, BINS>(io, first, sums, diffs, base);
            }
            Self::cyclic_group::<HALF, TAIL>(io, first, sums, diffs, HALF - TAIL);
        }
    }

    /// Compute BINS pairs of outputs starting at generator power `base`.
    #[inline(always)]
    fn cyclic_group<const HALF: usize, const BINS: usize>(
        io: &mut impl Port<V>,
        first: V,
        sums: &[V; HALF],
        diffs: &[V; HALF],
        base: usize,
    ) {
        let powers = &Rader::<R, false>::POWERS;
        let roots = V::Scalar::powers::<R>();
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
            io.write(powers[base + b + HALF].get(), even[b] - odd);
        }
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
    const { assert!(P * Q == R) }
    let values = &<T as FftRoots<R>>::VALUES;
    let mut table = [[values[0]; Q]; P];
    let mut u = 0;
    while u < P {
        let mut j = 0;
        while j < Q {
            let k = u * j;
            table[u][j] = values[if INVERSE { k } else { (R - k) % R }];
            j += 1;
        }
        u += 1;
    }
    table
}

const fn rader_factor_pair(p: usize) -> (usize, usize) {
    match factor_pair(p - 1) {
        Some(factors) => factors,
        None => (1, 1),
    }
}

// Cosines and sines at g^i for i in 0..R - 1.
pub(crate) struct Powers<T, const R: usize>(PhantomData<T>);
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
