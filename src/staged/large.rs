//! The first pass for primes P above `MAX_TUNED_LEN` if P - 1 is a fast length.
use super::convolution::Convolution;
use super::first_pass::{FirstInPlace, LanesPass, SoloPass};
use super::lanes::StageVector;
use super::later_passes::LaterPasses;
use super::plan::{FirstPass, Plan};
use super::tables::StagedTables;
use crate::with_const::with_const;
use crate::{Complex, FftScalar};
use core::marker::PhantomData;

/// A pass over columns of a prime length P, as convolutions of length P - 1.
pub(crate) struct LargePass<T, V, const W: usize, const N: usize, const INVERSE: bool>(
    PhantomData<(T, V)>,
);

impl<T: FftScalar, V: StageVector<T, W>, const W: usize, const N: usize, const INVERSE: bool>
    LargePass<T, V, W, N, INVERSE>
{
    const M: usize = StagedTables::<T, V, W, N, true>::LEN;
    const P: usize = Self::M + 1;
    pub(crate) const CONVOLUTION: Convolution<T, N> = {
        let order = StagedTables::<T, V, W, N, true>::TABLES.order(Self::M, W);
        Convolution::new(Self::P, &order, INVERSE)
    };

    #[inline(never)]
    pub(super) fn run(input: &[Complex<T>; N], output: &mut [Complex<T>; N], blocks: &[u32; N]) {
        let load = &T::convolution::<V, W, N, INVERSE>().load;
        let p = const {
            assert!(Self::P == Plan::new::<T>(N, W).first_radix());
            assert!(N.is_multiple_of(Self::P));
            Self::P
        };
        let blocks = &blocks[..N / p];
        for (c, &block) in blocks.iter().enumerate() {
            // `Tables::new` and `Convolution::new` check these. The minimum shows LLVM that they fit.
            let column = &mut output[(block as usize).min(N - p)..][..p];
            for (y, &i) in column.iter_mut().zip(load) {
                *y = input[c + (i as usize).min(p - 1) * blocks.len()];
            }
            Self::columns(column);
        }
    }

    /// Transforms columns whose samples are in the order of `Convolution::load`.
    // Called with one column, but without this loop some lengths were up to 7% slower.
    #[inline(never)]
    fn columns(data: &mut [Complex<T>]) {
        let convolution = T::convolution::<V, W, N, INVERSE>();
        let p = const { Self::P };
        for column in data.chunks_exact_mut(p) {
            // Both directions share the forward FFT.
            convolution.run(column, LargePass::<T, V, W, N, false>::inner);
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
                    with_const!(const R = plan.first_radix(); LanesPass::<T, V, W, R>::run_in_place::<N, true>)
                }
                FirstPass::Solo => {
                    with_const!(const R = plan.first_radix(); SoloPass::<T, R>::run_in_place)
                }
                _ => panic!("P - 1 has a large prime factor"),
            }
        };
        first(data);
        let later = const { &LaterPasses::<T>::new::<V, W, N, false, true>() };
        later.run(T::tables::<V, W, N, true>(), data);
    }
}
