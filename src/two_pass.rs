//! Two passes over a matrix, with one transpose in between. Both dimensions
//! have a butterfly. This engine runs most lengths up to `MAX_LEN`.
//!
//! [`schedule`] picks the dimensions. Native [`tiled`] kernels go first, with
//! real and imaginary parts in separate registers. The others work on a
//! [`Row`] of four interleaved samples.
use crate::butterflies::butterfly;
use crate::{Complex, FftRoots};
#[cfg(test)]
use crate::{FftScalar, SimdBackend};
use row::Row;

pub(crate) mod fused;
mod mixed;
#[cfg(any(target_arch = "x86_64", test, target_arch = "aarch64"))]
pub(crate) mod packed;
mod powers_of_two;
mod row;
mod schedule;
#[cfg(target_arch = "x86_64")]
mod short_first;
mod single;
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
pub(crate) mod tiled;

pub(crate) use row::multiply_spectrum;

// A single transform can reuse a row butterfly. Every lane is identical,
// so the optimizer can discard all but the first result.
#[inline(always)]
pub(crate) fn direct<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let bins = butterfly::<_, N, INVERSE, N, _>(|i| Row([input[i]; 4]));
    *output = bins.map(|row| row.0[0]);
}

pub(crate) const fn supports(n: usize) -> bool {
    matches!(n, 8 | 16 | 32 | 64 | 128) || schedule::supports(n)
}

#[inline(always)]
pub(crate) fn apply<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const RADER_INNER: bool,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    if (N == 16 && T::try_tiles::<INVERSE, 4, 4>(input, output))
        || (N == 64 && T::try_tiles::<INVERSE, 8, 8>(input, output))
    {
        return;
    }
    *output = match N {
        16 | 64 => powers_of_two::square::<_, N, INVERSE>(input),
        32 | 128 => powers_of_two::rectangle::<_, N, INVERSE>(input),
        8 => powers_of_two::two_by_four::<_, N, INVERSE>(input),
        _ if const { schedule::supports(N) } => {
            return mixed::apply::<_, N, INVERSE, RADER_INNER>(input, output)
        }
        _ => unreachable!("unsupported interleaved length"),
    };
}

#[cfg(test)]
#[test]
fn public_dispatch() {
    use crate::planner::{Algorithm, FftPlan};
    fn check<T: FftScalar, const N: usize, const INVERSE: bool>() {
        let plan = FftPlan::<N, INVERSE>::algorithm::<T>();
        assert_eq!(
            matches!(plan, Algorithm::Interleaved),
            T::Simd::LANES > 1,
            "unexpected plan for size {N}, {}, inverse={INVERSE}",
            core::any::type_name::<T>()
        );
    }
    fn check_size<const N: usize>() {
        check::<f32, N, false>();
        check::<f32, N, true>();
        check::<f64, N, false>();
        check::<f64, N, true>();
    }
    check_size::<8>();
    check_size::<16>();
    check_size::<32>();
    check_size::<64>();
    check_size::<128>();

    for n in 1..=crate::MAX_LEN {
        if let Some(height) = schedule::radix(n) {
            assert!(n.is_multiple_of(height) && n / height >= 4);
        }
    }
    check_size::<{ 8 * 17 }>();
    check_size::<{ 8 * 19 }>();
    check_size::<{ 8 * 23 }>();
    assert!(matches!(
        FftPlan::<6, false>::algorithm::<f32>(),
        Algorithm::Composite
    ));
    assert!(!matches!(
        FftPlan::<17, true>::algorithm::<f64>(),
        Algorithm::Interleaved
    ));
}
