//! For L = P - 1, a padded FFT of length M >= 2L - 1 leaves room for
//! the kernel's L entries and the L - 1 entries that wrap around the end.
use super::convolution::multiply;
use crate::factors::largest_factor;
use crate::with_const::with_const;
use crate::{Complex, FftScalar};

pub(super) const MAX_PADDED_LEN: usize = 16 * 8192;

pub(super) const fn padded_len(p: usize) -> usize {
    let (count, block_len) = padded_factors(p);
    count * block_len
}

// Dividing by 16 limits the block count to 9..=16 before rounding.
const fn padded_factors(p: usize) -> (usize, usize) {
    let shortest = 2 * (p - 1) - 1;
    let block_len = shortest.next_power_of_two() / 16;
    let count = match shortest.div_ceil(block_len) {
        11 => 12,
        13 => 14,
        15 => 16,
        n => n,
    };
    (count, block_len)
}

pub(super) const fn padded_pass<T: FftScalar, const N: usize, const INVERSE: bool>()
-> super::First<T, N> {
    let (count, block_len) = padded_factors(largest_factor(N));
    with_const!(const COUNT = count, one of [9 10 12 14 16];
        with_const!(const BLOCK_LEN = block_len, one of [32 64 128 256 512 1024 2048 4096 8192];
            run::<T, N, { COUNT * BLOCK_LEN }, INVERSE>))
}

/// Aligned so that vectors never straddle two cache lines.
#[repr(align(64))]
struct Buffer<T, const M: usize>([Complex<T>; M]);

#[inline(never)]
fn run<T: FftScalar, const N: usize, const M: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
    blocks: &[u32; N],
) {
    let p = const { largest_factor(N) };
    let columns = N / p;
    let tables = T::padded::<N, M, INVERSE>();
    let powers = &tables.powers[..p - 1];
    let zero = Complex::new(T::zero(), T::zero());
    let samples = &mut Buffer([zero; M]).0;
    let bins = &mut Buffer([zero; M]).0;

    for (c, &block) in blocks[..columns].iter().enumerate() {
        // The tables guarantee valid indices. min lets LLVM omit bounds checks.
        let column = &mut output[(block as usize).min(N - p)..][..p];
        let (values, padding) = samples.split_at_mut(p - 1);
        for (x, &i) in values.iter_mut().zip(powers) {
            *x = input[c + (i as usize).min(p - 1) * columns];
        }
        padding.fill(zero);

        forward(samples, bins);
        let first = input[c];
        column[0] = first + bins[0];
        for (x, &w) in bins.iter_mut().zip(&tables.spectrum) {
            *x = multiply(*x, w);
        }
        // Adding the first sample to DC contributes it to every bin.
        bins[0] = bins[0] + first;

        forward(bins, samples);
        // Reversal leaves result 0 in place and moves the other L - 1
        // results to the tail, in generator order.
        column[1] = samples[0];
        let remaining = &powers[1..];
        let tail = &samples[M - remaining.len()..];
        for (&i, &y) in remaining.iter().zip(tail) {
            column[(i as usize).min(p - 1)] = y;
        }
    }
}

#[inline(never)]
fn forward<T: FftScalar, const M: usize>(input: &[Complex<T>; M], output: &mut [Complex<T>; M]) {
    let run = const { crate::planner::kernel::<M, false, T>() };
    run(input, output);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn padded_length_rounds_up_to_a_supported_size() {
        assert_eq!(padded_len(2879), 6144);
        assert_eq!(padded_len(65537), MAX_PADDED_LEN);
        assert!(padded_len(65543) > MAX_PADDED_LEN);
    }

    #[test]
    fn padded_factors_fit_dispatch() {
        for p in crate::MAX_TUNED_LEN + 1..=65537 {
            let (count, block_len) = padded_factors(p);
            assert!(matches!(count, 9 | 10 | 12 | 14 | 16), "{p}");
            assert!(
                block_len.is_power_of_two() && matches!(block_len, 32..=8192),
                "{p}"
            );
            assert!(
                (2 * p - 3..=MAX_PADDED_LEN).contains(&(count * block_len)),
                "{p}"
            );
        }
    }
}
