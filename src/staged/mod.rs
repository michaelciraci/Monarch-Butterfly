//! One pass per radix, for any length.
//!
//! The first pass reads the input in digit-reversed order and transposes. Later
//! passes run in place on W adjacent columns. Short transforms specialize the
//! first few passes for their length. Longer ones share kernels by radix.
use crate::factors::largest_factor;
use crate::roots::{fill_roots, round_all};
use crate::simd::{Interleaved, Split};
use crate::with_const::with_const;
use crate::{Complex, FftScalar, Vector};
use core::marker::PhantomData;
use lanes::{StageVector, keeps_interleaved};
use large::{Schedule, schedule};
use passes::{
    First, FirstInPlace, first_pass_in_place, fixed_first_pass, later_passes, run_later, solo,
    solo_in_place,
};
use plan::{LEVELS, expect_plan};

mod interleaved;
mod lanes;
mod large;
mod passes;
mod plan;
mod radix;
mod tables;

pub use large::Convolution;
pub use plan::{FirstPass, try_plan};
pub(crate) use radix::{Powers, stage_roots};
pub use tables::Tables;

pub trait StagedTables<T: 'static, const N: usize> {
    const TABLES: Tables<T, N>;
    /// Only for large primes.
    const CONVOLUTION: Convolution<T, N>;
}

#[inline(always)]
pub fn transform<T: FftScalar, const N: usize, const INVERSE: bool>(
    x: &[Complex<T>; N],
    y: &mut [Complex<T>; N],
) {
    let run: fn(&[Complex<T>], &mut [Complex<T>]) = const {
        match (keeps_interleaved(N, size_of::<Complex<T>>()), lanes::<T>(N)) {
            (true, 2) => run_passes::<T, Interleaved<T>, 2, N, INVERSE>,
            (true, 4) => run_passes::<T, Interleaved<T>, 4, N, INVERSE>,
            (true, 8) => run_passes::<T, Interleaved<T>, 8, N, INVERSE>,
            (false, 8) => run_passes::<T, Split<T, T::Simd>, 8, N, INVERSE>,
            (false, 1) => run_passes::<T, Split<T, T::Simd>, 1, N, INVERSE>,
            (false, 2) => run_passes::<T, Split<T, T::Simd>, 2, N, INVERSE>,
            (false, 4) => run_passes::<T, Split<T, T::Simd>, 4, N, INVERSE>,
            _ => panic!("unexpected vector width"),
        }
    };
    run(x, y);
}

/// Columns per butterfly for length n.
pub const fn lanes<T: FftScalar>(n: usize) -> usize {
    if keeps_interleaved(n, size_of::<Complex<T>>()) {
        T::Simd::LANES / 2
    } else {
        T::Simd::LANES
    }
}

struct Whole<V, const W: usize>(PhantomData<V>);
impl<T: FftScalar, V: StageVector<T, W>, const W: usize, const N: usize> StagedTables<T, N>
    for Whole<V, W>
{
    const TABLES: Tables<T, N> = Tables::new::<V, W>(N, &roots(N));
    const CONVOLUTION: Convolution<T, N> = panic!("only large primes have one");
}

/// The transform with W samples per value V.
fn run_passes<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const N: usize,
    const INVERSE: bool,
>(
    x: &[Complex<T>],
    y: &mut [Complex<T>],
) {
    assert!(x.len() == N && y.len() == N);
    let first: First<T> = const {
        let plan = expect_plan::<T>(N, W);
        match plan.first {
            FirstPass::Lanes => {
                with_const!(const R = plan.radices[0]; fixed_first_pass::<T, V, W, R, INVERSE, N>)
            }
            FirstPass::Solo => with_const!(const R = plan.radices[0]; solo::<T, R, INVERSE>),
            FirstPass::Large => large_first_pass::<T, V, W, N, INVERSE>,
        }
    };
    let tables = T::tables::<Whole<V, W>, N>();
    let later = const { &later_passes::<T, V, W, INVERSE, N>(N) };
    let columns = const { expect_plan::<T>(N, W).columns(N) };
    first(x, y, &tables.blocks[..columns]);
    run_later(later, tables, y);
}

#[inline(never)]
fn large_first_pass<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const N: usize,
    const INVERSE: bool,
>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
    blocks: &[u32],
) {
    let load = const { &Outer::<T, V, W, N, INVERSE>::SCHEDULE.load };
    let p = const { Outer::<T, V, W, N, INVERSE>::P };
    assert!(input.len() == blocks.len() * p);
    for (c, &block) in blocks.iter().enumerate() {
        let column = &mut output[block as usize..][..p];
        for (y, &i) in column.iter_mut().zip(load) {
            *y = input[c + i as usize * blocks.len()];
        }
        Outer::<T, V, W, N, INVERSE>::columns(column);
    }
}

/// A first pass over columns of a prime length above `MAX_TUNED_LEN`.
trait Columns<T, const N: usize> {
    /// How many levels may follow.
    const DEPTH: usize;
    /// The sample in each position of a column.
    const LOAD: [u32; N];
    /// Transforms columns that are in load order.
    const RUN: FirstInPlace<T>;
}

struct NoColumns;
impl<T, const N: usize> Columns<T, N> for NoColumns {
    const DEPTH: usize = 0;
    const LOAD: [u32; N] = [0; N];
    const RUN: FirstInPlace<T> = |_| unreachable!();
}

/// A convolution of length P - 1, whose first pass can use the next level.
struct Large<T, V, Next, const W: usize, const N: usize, const INVERSE: bool>(
    PhantomData<(T, V, Next)>,
);

type Inner<T, V, Next, const W: usize, const N: usize> = Large<T, V, Next, W, N, false>;
type Fifth<T, V, const W: usize, const N: usize> = Inner<T, V, NoColumns, W, N>;
type Fourth<T, V, const W: usize, const N: usize> = Inner<T, V, Fifth<T, V, W, N>, W, N>;
type Third<T, V, const W: usize, const N: usize> = Inner<T, V, Fourth<T, V, W, N>, W, N>;
type Second<T, V, const W: usize, const N: usize> = Inner<T, V, Third<T, V, W, N>, W, N>;
type Outer<T, V, const W: usize, const N: usize, const INVERSE: bool> =
    Large<T, V, Second<T, V, W, N>, W, N, INVERSE>;

impl<
    T: FftScalar,
    V: StageVector<T, W>,
    Next: Columns<T, N>,
    const W: usize,
    const N: usize,
    const INVERSE: bool,
> Large<T, V, Next, W, N, INVERSE>
{
    const P: usize = large_prime(N, LEVELS - Next::DEPTH);
    const M: usize = Self::P.saturating_sub(1);
    const SCHEDULE: Schedule<N> = schedule(
        Self::P,
        &Self::TABLES.order(Self::M, W, &Next::LOAD),
        INVERSE,
    );

    /// The transform of length P - 1.
    fn inner(data: &mut [Complex<T>]) {
        let first: FirstInPlace<T> = const {
            let plan = expect_plan::<T>(Self::M, W);
            match plan.first {
                FirstPass::Lanes => {
                    with_const!(const R = plan.radices[0]; first_pass_in_place::<T, V, W, R>)
                }
                FirstPass::Solo => with_const!(const R = plan.radices[0]; solo_in_place::<T, R>),
                FirstPass::Large => Next::RUN,
            }
        };
        first(data);
        run_later(
            const { &later_passes::<T, V, W, false, N>(Self::M) },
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
    V: StageVector<T, W>,
    Next: Columns<T, N>,
    const W: usize,
    const N: usize,
    const INVERSE: bool,
> StagedTables<T, N> for Large<T, V, Next, W, N, INVERSE>
{
    const TABLES: Tables<T, N> = Tables::new::<V, W>(Self::M, &roots(Self::M));
    const CONVOLUTION: Convolution<T, N> = {
        let schedule = &Self::SCHEDULE;
        let inner = Large::<T, V, Next, W, N, false>::inner;
        Convolution::new(schedule, round_all(&schedule.factors), inner)
    };
}

impl<
    T: FftScalar,
    V: StageVector<T, W>,
    Next: Columns<T, N>,
    const W: usize,
    const N: usize,
    const INVERSE: bool,
> Columns<T, N> for Large<T, V, Next, W, N, INVERSE>
{
    const DEPTH: usize = Next::DEPTH + 1;
    const LOAD: [u32; N] = Self::SCHEDULE.load;
    const RUN: FirstInPlace<T> = Self::columns;
}

/// The large prime at a level of nesting, or 0.
const fn large_prime(mut n: usize, level: usize) -> usize {
    let mut i = 0;
    loop {
        let p = largest_factor(n);
        if p <= crate::MAX_TUNED_LEN {
            return 0;
        }
        i += 1;
        if i == level {
            return p;
        }
        n = p - 1;
    }
}

const fn roots<T: FftScalar, const N: usize>(n: usize) -> [Complex<T>; N] {
    let mut roots = [Complex::new(0.0, 0.0); N];
    fill_roots(&mut roots, n, n);
    round_all(&roots)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{FftRoots, simd::ScalarBackend};

    // Covers padded, overlapping and whole vectors, and is small enough for Miri.
    #[test]
    fn matches_the_definition() {
        fn check<const N: usize, const INVERSE: bool>() {
            let x: [Complex<f64>; N] = core::array::from_fn(|i| {
                Complex::new((i * i % 31) as f64 - 15.0, (i * 7 % 13) as f64 - 6.0)
            });
            let single = x.map(|z| Complex::new(z.re as f32, z.im as f32));
            let mut y = [Complex::new(f64::NAN, f64::NAN); N];
            let mut y32 = [Complex::new(f32::NAN, f32::NAN); N];
            let mut one_lane = y;
            transform::<f64, N, INVERSE>(&x, &mut y);
            transform::<f32, N, INVERSE>(&single, &mut y32);
            run_passes::<f64, Split<f64, ScalarBackend<f64>>, 1, N, INVERSE>(&x, &mut one_lane);
            for k in 0..N {
                let mut sum = Complex::new(0.0, 0.0);
                for (i, &z) in x.iter().enumerate() {
                    let w = <f64 as FftRoots<N>>::VALUES[i * k % N];
                    sum += z * if INVERSE { w } else { w.conj() };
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
        // Large primes, nested for 467.
        check::<211, true>();
        if !cfg!(miri) {
            check::<422, false>();
            check::<467, true>();
        }
    }
}
