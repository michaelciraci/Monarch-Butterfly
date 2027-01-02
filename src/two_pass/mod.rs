//! Two butterflies with a transpose in between, for most lengths up to `MAX_TUNED_LEN`.
use crate::{Complex, FftScalar, Vector};

mod grouped;
mod schedule;
mod single_column;
mod two_by_four;

#[inline(always)]
pub(crate) fn transform<T: FftScalar, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let run = const {
        if N == 8 && T::Compact::LANES == 8 {
            two_by_four::transform::<T, N, INVERSE>
        } else if crate::tuning::sse2_single(N, T::Simd::LANES) {
            single_column::kernel::<T, N, INVERSE>()
        } else if schedule::use_compact(N, T::Simd::LANES / 2) {
            grouped::kernel::<T, T::Compact, N, INVERSE>()
        } else {
            grouped::kernel::<T, T::Simd, N, INVERSE>()
        }
    };
    run(input, output);
}
