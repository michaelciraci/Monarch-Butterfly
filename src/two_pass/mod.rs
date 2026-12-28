//! Two butterflies with a transpose in between, for most lengths up to `MAX_TUNED_LEN`.
use crate::{Complex, FftScalar, Vector};

mod interleaved;
mod schedule;
mod single;
mod two_by_four;

#[inline(always)]
pub(crate) fn apply<T: FftScalar, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    if N == 8 {
        *output = two_by_four::transform::<_, N, INVERSE>(input);
        return;
    }
    let run = const {
        if crate::tuning::sse2_single(N, T::Simd::LANES) {
            single::kernel::<T, N, INVERSE>()
        } else {
            let samples = T::Simd::LANES / 2;
            // The second pass stores whole registers. Use AVX when the
            // matrix is too short for an eight-sample AVX-512 store.
            if samples > 4 && schedule::height(N, samples).unwrap() < samples {
                interleaved::kernel::<T, T::Compact, N, INVERSE>()
            } else {
                interleaved::kernel::<T, T::Simd, N, INVERSE>()
            }
        }
    };
    run(input, output)
}
