//! Two passes over a matrix, with one transpose in between. Both dimensions
//! have a butterfly. This engine runs most lengths up to `MAX_LEN`.
//!
//! [`mod@interleaved`] runs almost all of them, on every vector target. Long
//! f64 transforms on SSE2 use [`single`], and 8 has a kernel of its own.
use crate::{Complex, FftScalar, SimdBackend};
use row::Row;

mod interleaved;
pub(crate) mod packed;
mod row;
mod schedule;
mod single;
mod two_by_four;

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
    let run = const {
        if crate::planner::sse2_single(N, T::Simd::LANES) {
            single::kernel::<T, N, INVERSE>()
        } else {
            interleaved::kernel::<T, N, INVERSE>()
        }
    };
    run(input, output)
}
