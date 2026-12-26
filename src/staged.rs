//! One pass per radix for any length built from the radix kernels.
//!
//! Lengths, strides and factors are values computed from N. Only the radix is
//! a const argument, so every length shares the same passes. The first pass
//! reads the input in digit-reversed blocks and transposes. Later passes work
//! in place, with W adjacent columns per butterfly, and end in natural order.
//!
//! [`mod@plan`] picks the radices, [`tables`] holds what a transform reads,
//! [`passes`] runs them and [`radix`] has the butterflies. [`large`] handles
//! primes above `MAX_LEN`.
use crate::factors::largest_factor;
use crate::roots::{fill_roots, round_all};
use crate::simd::{Interleaved, Pack};
use crate::with_const::with_const;
use crate::{Complex, FftScalar, SimdBackend};
use core::marker::PhantomData;
use lanes::{keeps_interleaved, Lanes};
use large::{schedule, Schedule};
use passes::{fixed_first, join, later, solo, solo_in_place, start, First, Start};
use plan::{chosen, LEVELS};

mod interleaved;
mod lanes;
mod large;
mod passes;
mod plan;
mod radix;
mod tables;

pub use large::Convolution;
pub use plan::{plan, FirstPass};
pub(crate) use radix::{stage_roots, Powers};
pub use tables::Tables;

/// The large prime at a level of nesting for length n, or 0.
const fn large_prime(mut n: usize, level: usize) -> usize {
    let mut i = 0;
    loop {
        let p = largest_factor(n);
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

/// The constant tables of one transform, for the `Statics` borrows.
pub trait StagedTables<T: 'static, const N: usize> {
    const TABLES: Tables<T, N>;
    /// Only for large primes.
    const CONVOLUTION: Convolution<T, N>;
}

/// A first pass over columns whose length is a prime above `MAX_LEN`.
trait Columns<T, const N: usize> {
    /// How many large primes may still follow through P - 1.
    const DEPTH: usize;
    /// The sample in each position of a column.
    const LOAD: [u32; N];
    /// Transforms one column after another, each already in load order.
    const RUN: Start<T>;
}

/// The end of the nesting.
struct NoColumns;
impl<T, const N: usize> Columns<T, N> for NoColumns {
    const DEPTH: usize = 0;
    const LOAD: [u32; N] = [0; N];
    const RUN: Start<T> = |_| unreachable!();
}

/// One level of large primes: a convolution of length P - 1, whose own first
/// pass can use the next level.
struct Large<T, V, Next, const W: usize, const N: usize, const INV: bool>(
    PhantomData<(T, V, Next)>,
);

// The convolution always runs forward transforms, so inner levels do too.
type Inner<T, V, Next, const W: usize, const N: usize> = Large<T, V, Next, W, N, false>;
type Fifth<T, V, const W: usize, const N: usize> = Inner<T, V, NoColumns, W, N>;
type Fourth<T, V, const W: usize, const N: usize> = Inner<T, V, Fifth<T, V, W, N>, W, N>;
type Third<T, V, const W: usize, const N: usize> = Inner<T, V, Fourth<T, V, W, N>, W, N>;
type Second<T, V, const W: usize, const N: usize> = Inner<T, V, Third<T, V, W, N>, W, N>;
type Outer<T, V, const W: usize, const N: usize, const INV: bool> =
    Large<T, V, Second<T, V, W, N>, W, N, INV>;

impl<
        T: FftScalar,
        V: Lanes<T, W>,
        Next: Columns<T, N>,
        const W: usize,
        const N: usize,
        const INV: bool,
    > Large<T, V, Next, W, N, INV>
{
    const P: usize = large_prime(N, LEVELS - Next::DEPTH);
    const M: usize = Self::P.saturating_sub(1);
    const SCHEDULE: Schedule<N> =
        schedule(Self::P, &Self::TABLES.order(Self::M, W, &Next::LOAD), INV);

    /// The transform of length P - 1.
    fn inner(data: &mut [Complex<T>]) {
        let first: Start<T> = const {
            let plan = chosen::<T>(Self::M, W);
            match plan.first {
                FirstPass::Lanes => with_const!(plan.radices[0], R => start::<T, V, W, R>),
                FirstPass::Solo => with_const!(plan.radices[0], R => solo_in_place::<T, R>),
                FirstPass::Large => Next::RUN,
            }
        };
        first(data);
        join(
            const { &later::<T, V, W, false, N>(Self::M) },
            T::tables::<Self, N>(),
            data,
        );
    }

    #[inline(never)]
    fn columns(data: &mut [Complex<T>]) {
        let convolution = T::convolution::<Self, N>();
        let p = const { Self::P };
        for column in data.chunks_exact_mut(p) {
            convolution.run(column);
        }
    }
}

impl<
        T: FftScalar,
        V: Lanes<T, W>,
        Next: Columns<T, N>,
        const W: usize,
        const N: usize,
        const INV: bool,
    > StagedTables<T, N> for Large<T, V, Next, W, N, INV>
{
    const TABLES: Tables<T, N> = Tables::new::<V, W>(Self::M, &roots(Self::M));
    const CONVOLUTION: Convolution<T, N> = {
        let schedule = &Self::SCHEDULE;
        // Both directions share the forward inner transform.
        let inner = Large::<T, V, Next, W, N, false>::inner;
        Convolution::new(schedule, round_all(&schedule.factors), inner)
    };
}

impl<
        T: FftScalar,
        V: Lanes<T, W>,
        Next: Columns<T, N>,
        const W: usize,
        const N: usize,
        const INV: bool,
    > Columns<T, N> for Large<T, V, Next, W, N, INV>
{
    const DEPTH: usize = Next::DEPTH + 1;
    const LOAD: [u32; N] = Self::SCHEDULE.load;
    const RUN: Start<T> = Self::columns;
}

const fn roots<T: FftScalar, const N: usize>(n: usize) -> [Complex<T>; N] {
    let mut roots = [Complex::new(0.0, 0.0); N];
    fill_roots(&mut roots, n, n);
    round_all(&roots)
}

/// A first pass with a prime above `MAX_LEN`.
#[inline(never)]
fn large_first<T: FftScalar, V: Lanes<T, W>, const W: usize, const N: usize, const INV: bool>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
    blocks: &[u32],
) {
    let load = const { &Outer::<T, V, W, N, INV>::SCHEDULE.load };
    let p = const { Outer::<T, V, W, N, INV>::P };
    assert!(input.len() == blocks.len() * p);
    for (c, &block) in blocks.iter().enumerate() {
        let column = &mut output[block as usize..][..p];
        for (y, &i) in column.iter_mut().zip(load) {
            *y = input[c + i as usize * blocks.len()];
        }
        Outer::<T, V, W, N, INV>::columns(column);
    }
}

/// The tables of the transform of length N itself.
struct Whole<V, const W: usize>(PhantomData<V>);
impl<T: FftScalar, V: Lanes<T, W>, const W: usize, const N: usize> StagedTables<T, N>
    for Whole<V, W>
{
    const TABLES: Tables<T, N> = Tables::new::<V, W>(N, &roots(N));
    const CONVOLUTION: Convolution<T, N> = panic!("only large primes have one");
}

/// The staged transform with W samples per value V.
fn engine<T: FftScalar, V: Lanes<T, W>, const W: usize, const N: usize, const INV: bool>(
    x: &[Complex<T>],
    y: &mut [Complex<T>],
) {
    assert!(x.len() == N && y.len() == N);
    // Selecting in a const block instantiates one first pass.
    let first: First<T> = const {
        let plan = chosen::<T>(N, W);
        match plan.first {
            FirstPass::Lanes => {
                with_const!(plan.radices[0], R => fixed_first::<T, V, W, R, INV, N>)
            }
            FirstPass::Solo => with_const!(plan.radices[0], R => solo::<T, R, INV>),
            FirstPass::Large => large_first::<T, V, W, N, INV>,
        }
    };
    let tables = T::tables::<Whole<V, W>, N>();
    let later = const { &later::<T, V, W, INV, N>(N) };
    first(
        x,
        y,
        &tables.blocks[..const { N / chosen::<T>(N, W).radices[0] }],
    );
    join(later, tables, y);
}

/// Columns per butterfly for length n.
pub const fn lanes<T: FftScalar>(n: usize) -> usize {
    if keeps_interleaved(n, size_of::<Complex<T>>()) {
        T::Simd::LANES / 2
    } else {
        T::Simd::LANES
    }
}

/// An FFT of any length whose factors all have kernels.
#[inline(always)]
pub fn transform<T: FftScalar, const N: usize, const INV: bool>(
    x: &[Complex<T>],
    y: &mut [Complex<T>],
) {
    // Stable Rust needs literal widths.
    let run: fn(&[Complex<T>], &mut [Complex<T>]) = const {
        match (keeps_interleaved(N, size_of::<Complex<T>>()), lanes::<T>(N)) {
            (true, 2) => engine::<T, Interleaved<T, true>, 2, N, INV>,
            (true, 4) => engine::<T, Interleaved<T, true>, 4, N, INV>,
            (false, 1) => engine::<T, Pack<T, T::Simd>, 1, N, INV>,
            (false, 2) => engine::<T, Pack<T, T::Simd>, 2, N, INV>,
            (false, 4) => engine::<T, Pack<T, T::Simd>, 4, N, INV>,
            _ => panic!("unexpected vector width"),
        }
    };
    run(x, y);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{FftRoots, ScalarBackend};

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
            transform::<f64, N, INV>(&x, &mut y);
            transform::<f32, N, INV>(&single, &mut y32);
            // Targets without vectors use one lane.
            let mut one_lane = y;
            engine::<f64, Pack<f64, ScalarBackend<f64>>, 1, N, INV>(&x, &mut one_lane);
            for k in 0..N {
                let mut sum = Complex::new(0.0, 0.0);
                for (i, &z) in x.iter().enumerate() {
                    let w = <f64 as FftRoots<N>>::VALUES[i * k % N];
                    sum += z * if INV { w } else { w.conj() };
                }
                for y in [y[k], one_lane[k]] {
                    assert!((sum - y).norm() < 1e-10 * N as f64, "{N} bin {k}");
                }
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
