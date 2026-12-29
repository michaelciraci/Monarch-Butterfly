//! The first pass for primes above `MAX_TUNED_LEN`, and the convolutions nested in it.
use super::convolution::{Convolution, Schedule};
use super::first_pass::{FirstInPlace, first_pass_in_place, solo_in_place};
use super::lanes::StageVector;
use super::later_passes::SharedPasses;
use super::plan::{FirstPass, LEVELS, Plan};
use super::{StagedTables, Tables, roots};
use crate::factors::largest_factor;
use crate::roots::from_f64_all;
use crate::with_const::with_const;
use crate::{Complex, FftScalar};
use core::marker::PhantomData;

#[inline(never)]
pub(super) fn large_first_pass<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const N: usize,
    const INVERSE: bool,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
    blocks: &[u32; N],
) {
    let load = const { &Outer::<T, V, W, N, INVERSE>::SCHEDULE.load };
    let p = const {
        let p = Outer::<T, V, W, N, INVERSE>::P;
        assert!(p == Plan::new::<T>(N, W).radices[0]);
        assert!(N.is_multiple_of(p));
        p
    };
    let blocks = &blocks[..N / p];
    for (c, &block) in blocks.iter().enumerate() {
        // `Tables::new` and `Schedule::new` check these. The minimum shows LLVM that they fit.
        let column = &mut output[(block as usize).min(N - p)..][..p];
        for (y, &i) in column.iter_mut().zip(load) {
            *y = input[c + (i as usize).min(p - 1) * blocks.len()];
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
    const SCHEDULE: Schedule<N> = Schedule::new(
        Self::P,
        &Self::TABLES.order(Self::M, W, &Next::LOAD),
        INVERSE,
    );

    /// The transform of length P - 1.
    // Not inlined, because `Convolution::run` calls it twice.
    #[inline(never)]
    fn inner(data: &mut [Complex<T>]) {
        let first: FirstInPlace<T> = const {
            let plan = Plan::new::<T>(Self::M, W);
            match plan.first {
                FirstPass::Lanes => {
                    with_const!(const R = plan.radices[0]; first_pass_in_place::<T, V, W, R>)
                }
                FirstPass::Solo => with_const!(const R = plan.radices[0]; solo_in_place::<T, R>),
                FirstPass::Large => Next::RUN,
            }
        };
        first(data);
        let later = const { &SharedPasses::<T>::new::<V, W, false>(Self::M) };
        later.run(T::tables::<Self, N>(), data);
    }

    #[inline(never)]
    fn columns(data: &mut [Complex<T>]) {
        let convolution = T::convolution::<Self, N>();
        let p = const { Self::P };
        for column in data.chunks_exact_mut(p) {
            // Both directions share the forward FFT.
            convolution.run(column, Large::<T, V, Next, W, N, false>::inner);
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
        Convolution::new(schedule, from_f64_all(&schedule.factors))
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
