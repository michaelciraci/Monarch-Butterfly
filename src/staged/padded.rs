//! The first pass for primes P above `MAX_TUNED_LEN` if P - 1 is a slow length: Rader's
//! algorithm with the convolution padded to a fast one.
use super::convolution::{multiply, rader};
use crate::factors::largest_factor;
use crate::roots::from_f64_all;
use crate::with_const::with_const;
use crate::{Complex, FftScalar};
use core::marker::PhantomData;

pub(super) const MAX_PADDED_LEN: usize = 16 * 8192;

/// The length of the convolution for the prime p.
pub(super) const fn padded_len(p: usize) -> usize {
    let (step, unit) = padded_factors(p);
    step * unit
}

/// The first multiple of a power of two with room for the prime p, without the factors
/// 11 and 13.
const fn padded_factors(p: usize) -> (usize, usize) {
    let shortest = 2 * p - 3;
    let unit = shortest.next_power_of_two() / 16;
    let step = shortest.div_ceil(unit);
    let step = if step > 10 {
        step.next_multiple_of(2)
    } else {
        step
    };
    (step, unit)
}

pub(super) const fn padded_pass<T: FftScalar, const N: usize, const INVERSE: bool>()
-> super::First<T, N> {
    let (step, unit) = padded_factors(largest_factor(N));
    with_const!(const STEP = step, one of [9 10 12 14 16];
        with_const!(const UNIT = unit, one of [32 64 128 256 512 1024 2048 4096 8192];
            PaddedPass::<T, N, { STEP * UNIT }, INVERSE>::run))
}

/// What a convolution of length M reads.
pub struct PaddedTables<T, const M: usize> {
    /// Powers of the generator, for the first P - 1 positions.
    powers: [u32; M],
    /// The transform of the kernel, normalized.
    spectrum: [Complex<T>; M],
}

/// Aligned so that vectors never straddle two cache lines.
#[repr(align(64))]
struct Buffer<T, const M: usize>([Complex<T>; M]);

pub(crate) struct PaddedPass<T, const N: usize, const M: usize, const INVERSE: bool>(
    PhantomData<T>,
);

impl<T: FftScalar, const N: usize, const M: usize, const INVERSE: bool>
    PaddedPass<T, N, M, INVERSE>
{
    const P: usize = largest_factor(N);

    pub(crate) const TABLES: PaddedTables<T, M> = {
        let (powers, spectrum) = rader(Self::P, M, INVERSE);
        PaddedTables {
            powers,
            spectrum: from_f64_all(&spectrum),
        }
    };

    #[inline(never)]
    fn run(input: &[Complex<T>; N], output: &mut [Complex<T>; N], blocks: &[u32; N]) {
        let p = const { Self::P };
        let columns = N / p;
        let tables = T::padded::<N, M, INVERSE>();
        let powers = &tables.powers[..p - 1];
        let zero = Complex::new(T::zero(), T::zero());
        let (mut samples, mut bins) = (Buffer([zero; M]), Buffer([zero; M]));
        let (samples, bins) = (&mut samples.0, &mut bins.0);
        for (c, &block) in blocks[..columns].iter().enumerate() {
            // The minimums show LLVM that the indices fit.
            let output = &mut output[(block as usize).min(N - p)..][..p];
            let (values, padding) = samples.split_at_mut(p - 1);
            for (x, &i) in values.iter_mut().zip(powers) {
                *x = input[c + (i as usize).min(p - 1) * columns];
            }
            padding.fill(zero);
            forward(samples, bins);
            let first = input[c];
            output[0] = first + bins[0];
            for (x, &w) in bins.iter_mut().zip(&tables.spectrum) {
                *x = multiply(*x, w);
            }
            // This reaches every output.
            bins[0] = bins[0] + first;
            // The second transform is forward too, which reverses its results.
            forward(bins, samples);
            output[1] = samples[0];
            for (&i, &y) in powers[1..].iter().zip(&samples[M - (p - 2)..]) {
                output[(i as usize).min(p - 1)] = y;
            }
        }
    }
}

// Not inlined, because `run` calls it twice.
#[inline(never)]
fn forward<T: FftScalar, const M: usize>(input: &[Complex<T>; M], output: &mut [Complex<T>; M]) {
    let run = const { crate::planner::kernel::<M, false, T>() };
    run(input, output);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn padded_lengths_have_a_kernel() {
        // The last prime with room in `MAX_PADDED_LEN` is 65537.
        for p in crate::MAX_TUNED_LEN + 1..=65537 {
            let (step, unit) = padded_factors(p);
            assert!(matches!(step, 9 | 10 | 12 | 14 | 16), "{p}");
            assert!(unit.is_power_of_two() && matches!(unit, 32..=8192), "{p}");
            assert!((2 * p - 3..=MAX_PADDED_LEN).contains(&(step * unit)), "{p}");
        }
    }
}
