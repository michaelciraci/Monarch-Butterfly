//! One pass per radix, for any length.
//!
//! The first pass reads the input in digit-reversed order and transposes. Later
//! passes run in place on W adjacent columns. Short transforms specialize the
//! first few passes for their length. Longer ones share kernels by radix.
use crate::roots::{fill_roots, from_f64_all};
use crate::simd::{Interleaved, Split};
use crate::with_const::with_const;
use crate::{Complex, FftScalar, Vector};
use core::marker::PhantomData;
use first_pass::{First, fixed_first_pass, solo};
use lanes::{StageVector, keeps_interleaved};
use large::large_first_pass;
use later_passes::{later_passes, run_later};
use plan::expect_plan;

mod convolution;
mod cost;
mod first_pass;
mod lanes;
mod large;
mod later_passes;
mod plan;
mod radix;
mod spectrum;
mod tables;

pub use convolution::Convolution;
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

const fn roots<T: FftScalar, const N: usize>(n: usize) -> [Complex<T>; N] {
    let mut roots = [Complex::new(0.0, 0.0); N];
    fill_roots(&mut roots, n);
    from_f64_all(&roots)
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
