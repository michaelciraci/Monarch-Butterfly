//! Radix kernels: one short transform in every SIMD lane.
//!
//! Most radices are a single butterfly. Radix 16 runs as 2 x 8 to limit live
//! registers. Primes beyond the butterfly catalogue use Rader's algorithm.
use super::super::super::mixed::has_butterfly;
use super::super::MixedValue;
use super::{butterfly, Complex, FftRoots, FftScalar, Pack};
use crate::kernels::Rader;
use crate::planner::RADER_PLANS;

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

/// Whether a pass can use this radix.
pub(super) const fn has_radix(r: usize) -> bool {
    has_butterfly(r)
        || r < RADER_PLANS.slot.len() && RADER_PLANS.slot[r] != usize::MAX && split(r - 1).is_some()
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
pub(super) trait Kernel: MixedValue {
    fn run<const D: usize, const INV: bool, IO: Port<Self>>(io: &mut IO, work: &mut [Self; D]);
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
    work: &mut [V; D],
) {
    const { assert!(P * Q == D) }
    let rows = work.as_chunks_mut::<P>().0;
    for (j, row) in rows.iter_mut().enumerate() {
        *row = butterfly::<_, D, INV, P, _>(
            #[inline(always)]
            |i| io.read(i * Q + j),
        );
    }
    // Each bin u takes one value from every row.
    #[allow(clippy::needless_range_loop)]
    for u in 0..P {
        let bins = join::<_, D, INV, P, Q>(
            u,
            #[inline(always)]
            |j| rows[j][u],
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
    inner: [V; M],
}
impl<V: Copy, IO: Port<V>, const M: usize> Port<V> for Permuted<'_, IO, V, M> {
    #[inline(always)]
    fn read(&self, i: usize) -> V {
        self.outer.read(self.powers[i])
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        self.inner[k] = v;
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
    work: &mut [V; D],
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
        inner: *work,
    };
    two::<_, M, false, P, Q>(&mut port, work);
    let mut inner = port.inner;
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

// Every slot of RADER_PLANS. Stable Rust needs literals to index it in a
// const argument.
macro_rules! with_rader_slots {
    ($visit:ident $($args:tt)*) => {
        $visit!([0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23
                 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44
                 45 46 47] $($args)*)
    };
}
pub(super) use with_rader_slots;

// Select before monomorphization, so only the chosen kernel is instantiated.
macro_rules! select {
    ([$($slot:literal)*]) => {
        const {
            let f: fn(&mut IO, &mut [Self; D]) = if D == 16 {
                two::<_, D, INV, 2, 8>
            } else if has_butterfly(D) {
                |io, _| one::<_, D, INV>(io)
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
    ($t:ty) => {
        // The scalar is concrete, since Rader needs roots of other lengths.
        impl Kernel for Pack<$t, <$t as FftScalar>::Simd> {
            #[inline(always)]
            fn run<const D: usize, const INV: bool, IO: Port<Self>>(
                io: &mut IO,
                work: &mut [Self; D],
            ) {
                with_rader_slots!(select)(io, work)
            }
        }

        impl<const D: usize> Stages<D> for $t {
            #[inline(always)]
            fn stage<const S: usize, const R: usize, const INV: bool>(
            ) -> &'static [[Complex<Self>; R]; S] {
                const { &Roots::<$t, D, S, R, INV>::TABLE }
            }
        }
    };
}
implement!(f32);
implement!(f64);
