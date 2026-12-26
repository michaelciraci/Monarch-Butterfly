//! Two passes over a matrix, with one transpose in between. Both dimensions
//! have a butterfly. This engine runs most lengths up to `MAX_LEN`.
//!
//! [`schedule`] picks the dimensions. Native [`tiled`] kernels go first, with
//! real and imaginary parts in separate registers. The others work on a
//! [`Row`] of four interleaved samples.
use crate::butterflies::butterfly;
use crate::{Complex, FftScalar};
use row::Row;

#[cfg(all(target_arch = "x86_64", target_feature = "avx"))]
mod interleaved;
mod mixed;
#[cfg(any(target_arch = "x86_64", test))]
pub(crate) mod packed;
mod powers_of_two;
mod row;
mod schedule;
#[cfg(target_arch = "x86_64")]
mod short_first;
mod single;
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
pub(crate) mod tiled;

// A single transform can use a butterfly for whole registers. Every sample in
// a register is the same.
#[inline(always)]
pub(crate) fn direct<T: FftScalar, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    {
        use crate::simd::{Interleaved, SimdBackend};
        let bins = butterfly::<_, N, INVERSE, N, _>(
            #[inline(always)]
            |i| Interleaved::<T, false>(T::Simd::splat_sample(&input[i])),
        );
        for (out, bin) in output.iter_mut().zip(bins) {
            *out = bin.0.first_sample();
        }
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    {
        let bins = butterfly::<_, N, INVERSE, N, _>(|i| Row([input[i]; 4]));
        *output = bins.map(|row| row.0[0]);
    }
}

pub(crate) const fn supports(n: usize) -> bool {
    matches!(n, 8 | 16 | 32 | 64 | 128) || schedule::supports(n)
}

#[inline(always)]
pub(crate) fn apply<T: FftScalar, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    #[cfg(all(target_arch = "x86_64", target_feature = "avx"))]
    if N != 8 {
        let run = const { interleaved::kernel::<T, N, INVERSE>() };
        return run(input, output);
    }
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    if (N == 16 && tiled::try_transform::<T, N, INVERSE, 4, 4>(input, output))
        || (N == 64 && tiled::try_transform::<T, N, INVERSE, 8, 8>(input, output))
    {
        return;
    }
    *output = match N {
        16 | 64 => powers_of_two::square::<_, N, INVERSE>(input),
        32 | 128 => powers_of_two::rectangle::<_, N, INVERSE>(input),
        8 => powers_of_two::two_by_four::<_, N, INVERSE>(input),
        _ if const { schedule::supports(N) } => {
            return mixed::apply::<_, N, INVERSE>(input, output)
        }
        _ => unreachable!("unsupported interleaved length"),
    };
}
