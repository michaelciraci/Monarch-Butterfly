//! Two passes over a matrix, with one transpose in between. Both dimensions
//! have a butterfly. This engine runs most lengths up to `MAX_LEN`.
//!
//! [`mod@interleaved`] runs almost all of them, on every vector target. Long
//! f64 transforms on SSE2 use [`single`], and 8 has a kernel of its own.
use crate::butterflies::butterfly;
use crate::{Complex, FftScalar};
use row::Row;

#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
mod interleaved;
#[cfg(any(target_arch = "x86_64", test))]
pub(crate) mod packed;
mod row;
mod schedule;
#[cfg(target_arch = "x86_64")]
mod single;
mod two_by_four;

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
    n == 8 || schedule::radix(n).is_some()
}

#[inline(always)]
pub(crate) fn apply<T: FftScalar, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    if N == 8 {
        *output = two_by_four::transform::<_, N, INVERSE>(input);
        return;
    }
    #[cfg(target_arch = "x86_64")]
    if const { crate::planner::sse2_single(N, <T::Simd as crate::SimdBackend<T>>::LANES) } {
        let run = const { single::kernel::<T, N, INVERSE>() };
        return run(input, output);
    }
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    {
        let run = const { interleaved::kernel::<T, N, INVERSE>() };
        run(input, output)
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    unreachable!("two passes need vectors")
}
