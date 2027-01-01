//! The first pass for primes above `MAX_TUNED_LEN`, and the convolutions nested in it.
use super::convolution::{Convolution, Schedule};
use super::first_pass::{FirstInPlace, LanesPass, SoloPass};
use super::lanes::StageVector;
use super::later_passes::LaterPasses;
use super::plan::{FirstPass, Plan};
use super::tables::StagedTables;
use crate::roots::from_f64_all;
use crate::with_const::with_const;
use crate::{Complex, FftScalar};
use core::marker::PhantomData;

/// A pass over columns of a prime length P, as convolutions of length P - 1. The first
/// pass of those can be the next LEVEL. Level 1 is the first pass of length N.
pub(crate) struct LargePass<
    T,
    V,
    const W: usize,
    const N: usize,
    const INVERSE: bool,
    const LEVEL: usize,
>(PhantomData<(T, V)>);

impl<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const N: usize,
    const INVERSE: bool,
    const LEVEL: usize,
> LargePass<T, V, W, N, INVERSE, LEVEL>
{
    const M: usize = StagedTables::<T, V, W, N, LEVEL>::LEN;
    const P: usize = Self::M + 1;
    const SCHEDULE: Schedule<N> = {
        let load = match Plan::new::<T>(Self::M, W).first {
            FirstPass::Large => *Self::next_level().0,
            _ => [0; N],
        };
        let order = StagedTables::<T, V, W, N, LEVEL>::TABLES.order(Self::M, W, &load);
        Schedule::new(Self::P, &order, INVERSE)
    };
    pub(crate) const CONVOLUTION: Convolution<T, N> = {
        let schedule = &Self::SCHEDULE;
        Convolution::new(schedule, from_f64_all(&schedule.factors))
    };

    #[inline(never)]
    pub(super) fn run(input: &[Complex<T>; N], output: &mut [Complex<T>; N], blocks: &[u32; N]) {
        let load = const { &Self::SCHEDULE.load };
        let p = const {
            assert!(LEVEL == 1);
            assert!(Self::P == Plan::new::<T>(N, W).first_radix());
            assert!(N.is_multiple_of(Self::P));
            Self::P
        };
        let blocks = &blocks[..N / p];
        for (c, &block) in blocks.iter().enumerate() {
            // `Tables::new` and `Schedule::new` check these. The minimum shows LLVM that they fit.
            let column = &mut output[(block as usize).min(N - p)..][..p];
            for (y, &i) in column.iter_mut().zip(load) {
                *y = input[c + (i as usize).min(p - 1) * blocks.len()];
            }
            Self::columns(column);
        }
    }

    /// Transforms columns whose samples are in the order of `Schedule::load`.
    #[inline(never)]
    fn columns(data: &mut [Complex<T>]) {
        let convolution = T::convolution::<V, W, N, INVERSE, LEVEL>();
        let p = const { Self::P };
        for column in data.chunks_exact_mut(p) {
            // Both directions share the forward FFT.
            convolution.run(column, LargePass::<T, V, W, N, false, LEVEL>::inner);
        }
    }

    /// The transform of length P - 1.
    // Not inlined, because `Convolution::run` calls it twice.
    #[inline(never)]
    fn inner(data: &mut [Complex<T>]) {
        let first: FirstInPlace<T> = const {
            let plan = Plan::new::<T>(Self::M, W);
            match plan.first {
                FirstPass::Lanes => {
                    with_const!(const R = plan.first_radix(); LanesPass::<T, V, W, R>::run_in_place::<N, LEVEL>)
                }
                FirstPass::Solo => {
                    with_const!(const R = plan.first_radix(); SoloPass::<T, R>::run_in_place)
                }
                FirstPass::Large => Self::next_level().1,
            }
        };
        first(data);
        let later = const { &LaterPasses::<T, N>::new::<V, W, false, LEVEL>() };
        later.run(T::tables::<V, W, N, LEVEL>(), data);
    }

    /// The load order and the kernel of the next level.
    // Stable Rust rejects LEVEL + 1 as a const argument.
    const fn next_level() -> (&'static [u32; N], FirstInPlace<T>) {
        match LEVEL {
            1 => LargePass::<T, V, W, N, false, 2>::in_place(),
            2 => LargePass::<T, V, W, N, false, 3>::in_place(),
            3 => LargePass::<T, V, W, N, false, 4>::in_place(),
            4 => LargePass::<T, V, W, N, false, 5>::in_place(),
            _ => panic!("more levels than `Plan` allows"),
        }
    }

    const fn in_place() -> (&'static [u32; N], FirstInPlace<T>) {
        (const { &Self::SCHEDULE.load }, Self::columns)
    }
}
