//! Compile-time dispatch. Standalone transforms can use direct rows or
//! Rader. Inner transforms only use non-recursive kernels.
//!
//! Exceptions for particular CPUs are in [`measured`].
use crate::factors::{factorize, is_prime, smallest_factor};
use crate::fallback::{CooleyTukey, Split};
#[cfg(target_arch = "x86_64")]
use crate::primes::good_thomas::{good_thomas_pair, twice_prime};
use crate::primes::{OddButterfly, PrimeButterfly, Rader};
use crate::{two_pass, Complex, FftRoots, FftScalar, SimdBackend, MAX_LEN};

mod measured;
#[cfg(test)]
mod tests;

pub(crate) use measured::*;

/// Primes that can use the compact direct kernel. Smaller ones have their own
/// butterflies, which were faster below these measured limits.
pub(crate) const fn supports_cyclic(n: usize) -> bool {
    let smallest = if !cfg!(target_arch = "x86_64") {
        37
    } else if crate::simd::USE_FMA {
        31
    } else {
        29
    };
    n >= smallest && n <= MAX_LEN && is_prime(n)
}

/// Whether the staged engine runs this length. Above `MAX_LEN` nothing else
/// can. Below it, the engine runs a large prime factor P one column at a time
/// in its own kernel. That beats vectors of columns once P is large enough.
/// `lanes` is the number of scalars in a vector.
pub(crate) const fn prefer_staged(n: usize, lanes: usize, scalar: usize) -> bool {
    if n > MAX_LEN {
        return true;
    }
    if cfg!(target_arch = "x86_64") && crate::simd::USE_FMA && n == 128 {
        return true;
    }
    let plan = factorize(n);
    if plan.len < 2 {
        return false;
    }
    let p = plan.factors[plan.len - 1];
    let columns = n / p;
    if p >= 37 && (cfg!(target_arch = "aarch64") || lanes * scalar >= 32) {
        return true;
    }
    if cfg!(target_arch = "aarch64") {
        // Here the older plans have to split the columns into two vectors.
        return p >= 29 && scalar == 4 && columns > lanes;
    }
    if !cfg!(target_arch = "x86_64") || lanes * scalar != 16 || p < 29 {
        return false;
    }
    // SSE2. Rader works in rows of four samples, so partial rows cost it more.
    let whole_rows = p >= 37 && (p - 1).is_multiple_of(4);
    if scalar == 4 {
        return whole_rows;
    }
    match columns {
        // Rader needs a fast transform of length P - 1.
        2 => {
            let inner = factorize(p - 1);
            inner.factors[inner.len - 1] <= 13
        }
        3 => p < 37,
        _ => whole_rows && !columns.is_multiple_of(3),
    }
}

#[inline(always)]
pub(crate) fn transform<const N: usize, const INVERSE: bool, T: FftRoots<N>>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    const {
        assert!(N >= 1, "FFT length must be at least 1");
        assert!(
            N <= MAX_LEN || T::STAGED,
            "unsupported FFT length: above 200, only f32 and f64 on AArch64 and x86-64, \
             and a few lengths with large prime factors are missing"
        );
    }
    let input: &[_; N] = input.try_into().expect("input length must match FFT size");
    let output: &mut [_; N] = output
        .try_into()
        .expect("output length must match FFT size");

    // Select before instantiation. The small-plan factor and prime tables
    // end at MAX_LEN.
    type Run<S, const M: usize> = fn(&[Complex<S>; M], &mut [Complex<S>; M]);
    let run = const {
        if T::STAGED {
            large::<N, INVERSE, T> as Run<T, N>
        } else {
            small::<N, INVERSE, T> as Run<T, N>
        }
    };
    run(input, output)
}

#[inline(always)]
fn large<const N: usize, const INVERSE: bool, T: FftRoots<N>>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let done = T::try_staged::<INVERSE>(input, output);
    debug_assert!(done, "transform checks for a staged plan");
}

#[inline(always)]
fn small<const N: usize, const INVERSE: bool, T: FftRoots<N>>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    if let Some(run) = const {
        if FftPlan::<N, INVERSE>::direct_row::<T>() {
            type Kernel<S, const M: usize> = fn(&[Complex<S>; M], &mut [Complex<S>; M]);
            Some(two_pass::direct::<T, N, INVERSE> as Kernel<T, N>)
        } else {
            None
        }
    } {
        return run(input, output);
    }

    #[cfg(target_arch = "x86_64")]
    if const { prefer_padded_rader::<T>(N, T::Simd::LANES) }
        && T::try_padded_rader::<INVERSE>(input, output)
    {
        return;
    }
    if const { prefer_cyclic::<T>(N, T::Simd::LANES) } && T::try_cyclic::<INVERSE>(input, output) {
        return;
    }

    // Keep interleaved passes inlined through the caller's final stores.
    if const {
        matches!(
            FftPlan::<N, INVERSE>::algorithm::<T>(),
            Algorithm::Interleaved
        )
    } {
        two_pass::apply::<T, N, INVERSE, false>(input, output);
        return;
    }
    if const { prefer_interleaved_rader::<T>(N, T::Simd::LANES) }
        && T::try_interleaved_rader::<INVERSE>(input, output)
    {
        return;
    }
    FftPlan::<N, INVERSE>::apply_complex(input, output)
}

const fn prefer_direct_odd<const N: usize>() -> bool {
    let plan = factorize(N);
    // Account for the fixed recursive and scratch-buffer overhead in the
    // mixed-radix path when comparing it with the direct symmetric kernel.
    N * N <= N * plan.radix_sum() + 32 * plan.len
}

// Only non-recursive kernels can serve as inner FFTs. Keep availability
// separate from the cost model that selects Rader for the outer prime.
enum RaderInner {
    Interleaved,
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    Packed,
}

const fn rader_inner(m: usize) -> Option<RaderInner> {
    if two_pass::supports(m) {
        return Some(RaderInner::Interleaved);
    }
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if two_pass::packed::supports_four(m) {
        return Some(RaderInner::Packed);
    }
    None
}

// Reserve more slots than there are primes in 17..=MAX_LEN so extending the
// butterfly catalog does not require adding a dispatch case.
pub(crate) struct RaderPlans {
    pub(crate) slot: [usize; MAX_LEN + 1],
    pub(crate) inner: [usize; 48],
}

pub(crate) const RADER_PLANS: RaderPlans = {
    let mut plans = RaderPlans {
        slot: [usize::MAX; MAX_LEN + 1],
        inner: [0; 48],
    };
    let mut count = 0;
    let mut n = 17;
    while n <= MAX_LEN {
        if is_prime(n) && rader_inner(n - 1).is_some() {
            plans.slot[n] = count;
            plans.inner[count] = n - 1;
            count += 1;
        }
        n += 2;
    }
    plans
};

const fn prefer_interleaved_rader<T: FftScalar>(n: usize, lanes: usize) -> bool {
    if !matches!(lanes, 2 | 4 | 8) || RADER_PLANS.slot[n] == usize::MAX {
        return false;
    }
    // Four packed prime transforms improved both directions consistently
    // for f64. Keep f32 on the direct butterfly.
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if matches!(rader_inner(n - 1), Some(RaderInner::Packed)) {
        return T::PREFER_LARGE_RADER;
    }
    // The direct odd kernel pairs symmetric
    // samples. Rader pays for two FFTs and a pointwise product.
    let m = n - 1;
    m / 2 > 2 * factorize(m).radix_sum() + 1
}

/// Whether to use Rader with a zero-padded convolution. FMA makes the direct
/// kernel as fast. With two f64 lanes it also beats the packed inner transform.
#[cfg(target_arch = "x86_64")]
const fn prefer_padded_rader<T: FftScalar>(n: usize, lanes: usize) -> bool {
    padded_rader(n)
        && !crate::simd::USE_FMA
        && (lanes == 2 || matches!(lanes, 4 | 8) && !prefer_interleaved_rader::<T>(n, lanes))
}

/// Whether a prime should use the compact direct kernel. It beats the plain
/// symmetric kernel at every length it supports, so only Rader competes.
const fn prefer_cyclic<T: FftScalar>(n: usize, lanes: usize) -> bool {
    if !supports_cyclic(n) || !matches!(lanes, 2 | 4 | 8) {
        return false;
    }
    if !prefer_interleaved_rader::<T>(n, lanes) {
        return true;
    }
    // Packed inner transforms suit AVX without FMA. The rule below overprices
    // their large prime factor.
    #[cfg(target_arch = "x86_64")]
    if matches!(rader_inner(n - 1), Some(RaderInner::Packed)) {
        return crate::simd::USE_FMA;
    }
    // With 128-bit vectors Rader was faster almost everywhere it is offered.
    // AVX halves the direct sums but not Rader's shuffles, and FMA halves
    // them again.
    if lanes * size_of::<T>() < 32 {
        return false;
    }
    let half = n / 2;
    let direct: usize = half * half.next_multiple_of(lanes);
    let rader: usize = (n - 1) * factorize(n - 1).radix_sum();
    // Fitted over all primes. Rader works in rows of four samples. A whole row
    // fills an f32 vector, so partial rows cost it half as much again.
    let mut factor: usize = if crate::simd::USE_FMA { 24 } else { 14 };
    if lanes == 8 && !(n - 1).is_multiple_of(4) {
        factor += factor / 2;
    }
    10 * direct < factor * rader
}

// The generic inner FFT handles small-radix factors up to 11.
pub(crate) const fn supports_rader(n: usize) -> bool {
    if n < 17 || !is_prime(n) {
        return false;
    }
    let mut inner = n - 1;
    while inner > 1 {
        let factor = smallest_factor(inner);
        if factor > 11 {
            return false;
        }
        inner /= factor;
    }
    true
}

#[derive(Copy, Clone)]
pub(crate) enum Algorithm {
    Identity,
    Rader,
    Interleaved,
    OddButterfly,
    Composite,
}

// The size is decomposed once as const data. The selected branch and each
// factor slot are then specialized independently for every `N`.
pub(crate) struct FftPlan<const N: usize, const INVERSE: bool>;

impl<const N: usize, const INVERSE: bool> FftPlan<N, INVERSE> {
    // Standalone odd transforms only. Swapping each non-DC input pair
    // lets the inverse reuse the forward arithmetic and output order.
    const fn swap_inverse_pairs<T: FftScalar>() -> bool {
        if !INVERSE {
            return false;
        }
        let single = core::mem::size_of::<T>() == core::mem::size_of::<f32>();
        if cfg!(target_arch = "x86_64") {
            matches!(N, 9 | 11) || (single && N == 13) || (!single && N == 3)
        } else if cfg!(all(
            target_arch = "aarch64",
            any(target_os = "macos", target_os = "linux")
        )) {
            N == 9 || (single && matches!(N, 3 | 5 | 7))
        } else {
            false
        }
    }

    const fn direct_row<T: FftScalar>() -> bool {
        // The direct f64 row was consistently faster for inverse 5 and 7.
        // Forward 7 was also faster on Linux ARM, but varied across x86 CPUs.
        let x86 = cfg!(target_arch = "x86_64");
        let arm = cfg!(all(target_arch = "aarch64", target_os = "linux"));
        let apple = cfg!(all(target_arch = "aarch64", target_os = "macos"));
        let measured = (INVERSE && (x86 || arm)) || (N == 7 && arm);
        // Without hardware FMA, the shared rows beat the scalar odd butterfly
        // through 9 points. From 11 the scalar loop wins, by half in f64.
        let unfused_x86 = x86 && !cfg!(target_feature = "fma");
        N == 6
            || (unfused_x86 && matches!(N, 3 | 5 | 7 | 9))
            || (N == 5 && x86 && T::PREFER_DIRECT_FIVE)
            || (matches!(N, 5 | 7) && T::PREFER_DIRECT_ODD_F64 && (measured || apple))
    }

    const ALGORITHM: Algorithm = if N == 1 {
        Algorithm::Identity
    } else if N % 2 == 1 && (is_prime(N) || prefer_direct_odd::<N>()) {
        Algorithm::OddButterfly
    } else {
        Algorithm::Composite
    };

    // The tested scalar, NEON, and SSE2 backends favored Rader for this large
    // f64 family; smaller lengths and f32 did not consistently benefit.
    const fn measured_rader<T: FftScalar>() -> bool {
        T::PREFER_LARGE_RADER && N >= 160 && supports_rader(N)
    }

    pub(crate) const fn algorithm<T: FftScalar>() -> Algorithm {
        if matches!(T::Simd::LANES, 2 | 4 | 8) && two_pass::supports(N) {
            return Algorithm::Interleaved;
        }
        if Self::measured_rader::<T>() {
            Algorithm::Rader
        } else {
            Self::ALGORITHM
        }
    }

    // N is one less than the outer prime. AVX and AVX+FMA use eight
    // lanes for f32 and four for f64. Select each precision independently.
    const fn outline_rader_inner<T: FftScalar>() -> bool {
        if cfg!(target_arch = "aarch64") {
            return true;
        }
        if !cfg!(target_arch = "x86_64") {
            return false;
        }
        match (T::Simd::LANES, core::mem::size_of::<T>()) {
            (2, 8) => sse2_rader_columns(N, 2),
            (8, 4) => matches!(N, 88 | 96 | 112 | 180 | 192),
            (4, 8) => matches!(N, 96 | 138 | 162 | 180 | 192),
            _ => false,
        }
    }

    #[inline(always)]
    pub(crate) fn apply_rader_inner<T: FftRoots<N>>(
        input: &[Complex<T>; N],
        output: &mut [Complex<T>; N],
    ) {
        if const { Self::outline_rader_inner::<T>() } {
            Self::outlined_rader_inner(input, output)
        } else {
            Self::run_rader_inner(input, output)
        }
    }

    #[inline(never)]
    fn outlined_rader_inner<T: FftRoots<N>>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
        Self::run_rader_inner(input, output)
    }

    #[inline(always)]
    fn run_rader_inner<T: FftRoots<N>>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
        match const { rader_inner(N) } {
            Some(RaderInner::Interleaved) => two_pass::apply::<T, N, INVERSE, true>(input, output),
            #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
            Some(RaderInner::Packed) => {
                let run = const { two_pass::packed::kernel::<T, N, INVERSE>() }
                    .expect("packed Rader inner");
                run(input, output);
            }
            None => unreachable!("unsupported Rader inner length"),
        }
    }

    fn apply_complex<T: FftRoots<N>>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
        #[cfg(target_arch = "x86_64")]
        if const { twice_prime(N) } {
            return good_thomas_pair::<T, N, INVERSE>(input, output);
        }
        #[cfg(target_arch = "x86_64")]
        if let Some(run) = const {
            if matches!(Self::algorithm::<T>(), Algorithm::Composite) {
                two_pass::packed::kernel::<T, N, INVERSE>()
            } else {
                None
            }
        } {
            return run(input, output);
        }
        // Small odd transforms can read complex pairs directly. All other
        // remaining kernels operate on split real and imaginary arrays.
        let algorithm = const { Self::algorithm::<T>() };
        if matches!(algorithm, Algorithm::OddButterfly) && OddButterfly::<N>::SUPPORTED {
            if const { Self::swap_inverse_pairs::<T>() } {
                return OddButterfly::<N, true>::apply::<false, T>(input, output);
            }
            return OddButterfly::<N>::apply::<INVERSE, T>(input, output);
        }
        let input = Split::from_complex(input);
        match algorithm {
            Algorithm::Interleaved => unreachable!("interleaved input handled by transform"),
            Algorithm::Identity => input,
            Algorithm::Rader => Rader::<N, INVERSE>::split(input),
            Algorithm::OddButterfly => PrimeButterfly::<T, N, INVERSE>::split(input),
            Algorithm::Composite => CooleyTukey::<N, INVERSE>::split(input),
        }
        .write_complex(output)
    }
}
