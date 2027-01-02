//! Each pass builds larger FFTs until one covers the whole input.
//!
//! For example, a 15-point plan with radices [3, 5] reads the input as three
//! rows of five samples. Column c contains samples c, c + 5 and c + 10.
//! The first pass writes each column FFT as a contiguous block of three bins.
//! The next pass takes bin k from all five blocks, applies the twiddles and
//! runs a five-point FFT. Its outputs go to k, k + 3, ..., k + 12.
use crate::simd::{Interleaved, Split};
use crate::with_const::with_const;
use crate::{Complex, FftScalar, Vector};
use core::marker::PhantomData;
use first_pass::{First, LanesPass, SoloPass};
use lanes::keeps_interleaved;
use later_passes::LaterPasses;

mod columns;
mod convolution;
mod cost;
mod first_pass;
mod lanes;
mod large;
mod later_passes;
mod padded;
mod plan;
mod radix;
mod spectrum;
mod tables;

pub use convolution::{Convolution, RaderTables};
pub use lanes::StageVector;
pub(crate) use large::LargePass;
pub use plan::{FirstPass, Plan};
pub(crate) use radix::{Powers, stage_roots};
pub(crate) use tables::StagedTables;
pub use tables::Tables;

#[inline(always)]
pub fn transform<T: FftScalar, const N: usize, const INVERSE: bool>(
    x: &[Complex<T>; N],
    y: &mut [Complex<T>; N],
) {
    let run: fn(&[Complex<T>; N], &mut [Complex<T>; N]) = const {
        match (keeps_interleaved(N, size_of::<Complex<T>>()), lanes::<T>(N)) {
            (true, 2) => Whole::<T, Interleaved<T>, 2, N>::run::<INVERSE>,
            (true, 4) => Whole::<T, Interleaved<T>, 4, N>::run::<INVERSE>,
            (true, 8) => Whole::<T, Interleaved<T>, 8, N>::run::<INVERSE>,
            (false, 8) => Whole::<T, Split<T, T::Simd>, 8, N>::run::<INVERSE>,
            (false, 1) => Whole::<T, Split<T, T::Simd>, 1, N>::run::<INVERSE>,
            (false, 2) => Whole::<T, Split<T, T::Simd>, 2, N>::run::<INVERSE>,
            (false, 4) => Whole::<T, Split<T, T::Simd>, 4, N>::run::<INVERSE>,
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

/// The whole transform, with W samples per value V.
struct Whole<T, V, const W: usize, const N: usize>(PhantomData<(T, V)>);

impl<T: FftScalar, V: StageVector<T, W>, const W: usize, const N: usize> Whole<T, V, W, N> {
    fn run<const INVERSE: bool>(x: &[Complex<T>; N], y: &mut [Complex<T>; N]) {
        let first: First<T, N> = const {
            let plan = Plan::new::<T>(N, W);
            match plan.first {
                FirstPass::Lanes => {
                    with_const!(const R = plan.first_radix(); LanesPass::<T, V, W, R>::run::<INVERSE, N>)
                }
                FirstPass::Solo => {
                    with_const!(const R = plan.first_radix(); SoloPass::<T, R>::run::<INVERSE, N>)
                }
                FirstPass::Rader => LargePass::<T, V, W, N, INVERSE>::run,
                FirstPass::PaddedRader => padded::padded_pass::<T, N, INVERSE>(),
            }
        };
        let tables = T::tables::<V, W, N, false>();
        let later = const { &LaterPasses::<T>::new::<V, W, N, INVERSE, false>() };
        first(x, y, &tables.blocks);
        later.run(tables, y);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::FftRoots;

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
            Whole::<f64, Split<f64, f64>, 1, N>::run::<INVERSE>(&x, &mut one_lane);
            // Too slow for Miri, which only has to run the kernels.
            if cfg!(miri) {
                return;
            }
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
        // A 3 x 11 plan fits eight lanes in the first pass and leaves
        // three columns for the short pass on four- and eight-lane targets.
        check::<33, true>();
        check::<64, false>();
        check::<98, true>();
        check::<135, false>();
        // Split chunks between passes of one lane.
        check::<256, true>();
        check::<343, true>();
        check::<74, false>();
        // Radix 59 leaves one pair in the last group on AArch64.
        check::<708, false>();
        check::<211, true>();
        if !cfg!(miri) {
            check::<422, false>();
            check::<467, true>();
        }
    }
}
