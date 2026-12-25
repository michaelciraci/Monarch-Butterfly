//! Compile-time dispatch. Standalone transforms can use direct rows or
//! Rader. Inner transforms only use non-recursive kernels.
use crate::factors::{factorize, is_prime, smallest_factor};
#[cfg(target_arch = "x86_64")]
use crate::kernels::good_thomas::{good_thomas_pair, twice_prime};
use crate::kernels::{
    CooleyTukey, OddButterfly, PrimeButterfly, Rader, Radix2Butterfly, Radix3PowerOfTwo,
    Radix9Square, Split,
};
use crate::{interleaved, Complex, FftRoots, FftScalar, SimdBackend, MAX_FACTORS, MAX_LEN};

// Standalone schedules only. On SSE2, the unrolled passes improved both
// directions in every paired f32 trial at these lengths. Keep f64 tiled.
#[cfg(any(target_arch = "x86_64", test))]
pub(crate) const fn sse2_short(n: usize, lanes: usize) -> bool {
    lanes == 4
        && matches!(
            n,
            24 | 27 | 36 | 48 | 54 | 55 | 63 | 77 | 80 | 81 | 84 | 88 | 96 | 99 | 112 | 120 | 192
        )
}

// The AVX and AVX+FMA schedules agree on the first butterfly length.
#[cfg(any(target_arch = "x86_64", test))]
pub(crate) const fn avx_height(n: usize, lanes: usize) -> Option<usize> {
    match (lanes, n) {
        (8, 36 | 48 | 72) | (4, 48) => Some(4),
        (4, 12) => Some(2),
        (4, 72) => Some(12),
        _ => None,
    }
}

#[test]
fn standalone_schedule_scope() {
    for n in 1..=MAX_LEN {
        assert!(!sse2_short(n, 2));
        assert_eq!(avx_height(n, 8).is_some(), matches!(n, 36 | 48 | 72));
        assert_eq!(avx_height(n, 4).is_some(), matches!(n, 12 | 48 | 72));
    }
    assert_eq!((1..=MAX_LEN).filter(|&n| sse2_short(n, 4)).count(), 17);
    assert!(!sse2_short(72, 4));
    assert_eq!(avx_height(72, 8), Some(4));
    assert_eq!(avx_height(72, 4), Some(12));
}

// SSE2 f64. Pair single columns and unrolled stores with outlined
// inner FFTs. At 112 the enclosing 113-point transform favors four columns.
pub(crate) const fn sse2_rader_columns(inner: usize, lanes: usize) -> bool {
    cfg!(target_arch = "x86_64") && lanes == 2 && matches!(inner, 60 | 70 | 72 | 78 | 88 | 96)
}

// All AVX f32 Rader plans use pre-rounded spectra. Other backends
// still convert the normalized f64 coefficients during multiplication.
pub(crate) const fn precompute_rader_f32(lanes: usize) -> bool {
    cfg!(target_arch = "x86_64") && lanes == 8
}

// Four-lane tails won in both directions on all four AVX and AVX+FMA
// runners for the primes 37 and 41 as 2p and 3p stages.
pub(crate) const fn narrow_prime_tail(n: usize, lanes: usize) -> bool {
    cfg!(target_arch = "x86_64") && lanes == 8 && matches!(n, 74 | 82 | 123)
}

// f32 only. Match the outer length of the measured 2p and 3p stages.
// SSE2 always overlaps. That was measured when its scalar tail still called
// fmaf, and has not been timed against the cheaper tail. The AVX lengths
// improved by >5% in every trial on EPYC AVX and Xeon AVX+FMA.
pub(crate) const fn overlap_prime_tail(n: usize, lanes: usize) -> bool {
    cfg!(target_arch = "x86_64") && (lanes == 4 || lanes == 8 && matches!(n, 122 | 146 | 178 | 183))
}

// With hardware FMA, two independent multiply-adds beat a scale and two adds.
// NEON varied by CPU and keeps the latter.
pub(crate) const FUSED_RADIX3: bool = crate::simd::USE_FMA;

/// Inner length of the zero-padded Rader transform for x86 without FMA. These
/// primes have no fast transform of length N - 1.
#[cfg(target_arch = "x86_64")]
pub(crate) const PADDED_RADER: usize = 360;
#[cfg(target_arch = "x86_64")]
pub(crate) const fn padded_rader(n: usize) -> bool {
    matches!(n, 167 | 173 | 179)
}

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
    #[cfg(feature = "plan-lab")]
    if let Some(run) = const { interleaved::lab_kernel::<T, N, INVERSE>() } {
        return run(input, output);
    }

    if let Some(run) = const {
        if FftPlan::<N, INVERSE>::direct_row::<T>() {
            type Kernel<S, const M: usize> = fn(&[Complex<S>; M], &mut [Complex<S>; M]);
            Some(interleaved::direct::<T, N, INVERSE> as Kernel<T, N>)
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
        interleaved::apply::<T, N, INVERSE, false>(input, output);
        return;
    }
    if const { prefer_interleaved_rader::<T>(N, T::Simd::LANES) }
        && T::try_interleaved_rader::<INVERSE>(input, output)
    {
        return;
    }
    FftPlan::<N, INVERSE>::apply_complex(input, output)
}

const fn has_radix3_power_of_two(n: usize) -> bool {
    if n < 6 || !n.is_multiple_of(3) {
        return false;
    }
    (n / 3).is_power_of_two()
}

// Across the measured backends, the generic mixed-radix path wins for the
// larger members of this family; the specialized path remains useful below it.
const MIN_GENERIC_RADIX3_POWER_OF_TWO: usize = 96;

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
    if interleaved::supports(m) {
        return Some(RaderInner::Interleaved);
    }
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if interleaved::composite::supports_four(m) {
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
    Radix2,
    Rader,
    Radix9Square,
    Radix3PowerOfTwo,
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
    } else if N.is_power_of_two() {
        Algorithm::Radix2
    } else if N == 9 * 9 {
        Algorithm::Radix9Square
    } else if has_radix3_power_of_two(N) && N < MIN_GENERIC_RADIX3_POWER_OF_TWO {
        Algorithm::Radix3PowerOfTwo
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
        if matches!(T::Simd::LANES, 2 | 4 | 8) && interleaved::supports(N) {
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
            Some(RaderInner::Interleaved) => {
                interleaved::apply::<T, N, INVERSE, true>(input, output)
            }
            #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
            Some(RaderInner::Packed) => {
                let run = const { interleaved::composite::kernel::<T, N, INVERSE>() }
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
                interleaved::composite::kernel::<T, N, INVERSE>()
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
            Algorithm::Radix2 => Radix2Butterfly::<N, INVERSE>::split(input),
            Algorithm::Rader => Rader::<N, INVERSE>::split(input),
            Algorithm::Radix9Square => Radix9Square::<T, N, INVERSE>::split(input),
            Algorithm::Radix3PowerOfTwo => Radix3PowerOfTwo::<N, INVERSE>::split(input),
            Algorithm::OddButterfly => PrimeButterfly::<T, N, INVERSE, MAX_FACTORS>::split(input),
            Algorithm::Composite => CooleyTukey::<N, INVERSE>::split(input),
        }
        .write_complex(output)
    }
}

#[test]
fn rader_outline_scope() {
    let all = cfg!(target_arch = "aarch64");
    let avx = cfg!(all(
        target_arch = "x86_64",
        target_feature = "avx",
        not(feature = "simd-audit-sse2")
    ));
    assert_eq!(
        FftPlan::<88, false>::outline_rader_inner::<f32>(),
        all || avx
    );
    let sse2 = cfg!(target_arch = "x86_64") && !avx;
    assert_eq!(
        FftPlan::<88, true>::outline_rader_inner::<f64>(),
        all || sse2
    );
    for inner in 1..crate::MAX_LEN {
        assert_eq!(
            sse2_rader_columns(inner, 2),
            cfg!(target_arch = "x86_64") && matches!(inner + 1, 61 | 71 | 73 | 79 | 89 | 97)
        );
        assert!(!sse2_rader_columns(inner, 4));
    }
    assert_eq!(
        FftPlan::<112, true>::outline_rader_inner::<f32>(),
        all || avx
    );
    assert_eq!(FftPlan::<112, false>::outline_rader_inner::<f64>(), all);
    assert_eq!(FftPlan::<162, false>::outline_rader_inner::<f32>(), all);
    assert_eq!(
        FftPlan::<162, true>::outline_rader_inner::<f64>(),
        all || avx
    );
    assert_eq!(
        FftPlan::<192, false>::outline_rader_inner::<f32>(),
        all || avx
    );
    assert_eq!(
        FftPlan::<192, true>::outline_rader_inner::<f64>(),
        all || avx
    );
    assert_eq!(FftPlan::<190, false>::outline_rader_inner::<f32>(), all);
    assert_eq!(FftPlan::<190, true>::outline_rader_inner::<f64>(), all);
}

#[test]
fn precomputed_rader_scope() {
    for lanes in [1, 2, 4, 8] {
        let avx = cfg!(target_arch = "x86_64") && lanes == 8;
        assert_eq!(precompute_rader_f32(lanes), avx);
    }
}

#[test]
fn prime_tail_scope() {
    let x86 = cfg!(target_arch = "x86_64");
    for n in 1..=MAX_LEN {
        assert_eq!(overlap_prime_tail(n, 4), x86);
        assert!(!overlap_prime_tail(n, 2));
        assert!(!narrow_prime_tail(n, 4));
        assert!(!(narrow_prime_tail(n, 8) && overlap_prime_tail(n, 8)));
    }
    for n in [74, 82, 123] {
        assert_eq!(narrow_prime_tail(n, 8), x86);
    }
    for n in [122, 146, 178, 183] {
        assert_eq!(overlap_prime_tail(n, 8), x86);
    }
}

#[test]
fn cyclic_scope() {
    for n in 1..=MAX_LEN {
        for lanes in [1, 2, 4, 8] {
            for (cyclic, rader) in [
                (
                    prefer_cyclic::<f32>(n, lanes),
                    prefer_interleaved_rader::<f32>(n, lanes),
                ),
                (
                    prefer_cyclic::<f64>(n, lanes),
                    prefer_interleaved_rader::<f64>(n, lanes),
                ),
            ] {
                if lanes == 1 || !supports_cyclic(n) {
                    assert!(!cyclic);
                } else {
                    assert!(cyclic || rader, "{n} with {lanes} lanes");
                }
            }
        }
    }
    // No fast transform of length N - 1, or a cheap one.
    for n in [83, 107, 167, 179] {
        assert!(prefer_cyclic::<f32>(n, 8) && prefer_cyclic::<f64>(n, 2));
    }
    assert!(!prefer_cyclic::<f32>(193, 8) && !prefer_cyclic::<f64>(193, 4));
    #[cfg(target_arch = "x86_64")]
    for n in 1..=MAX_LEN {
        let padded = !crate::simd::USE_FMA && matches!(n, 167 | 173 | 179);
        assert_eq!(prefer_padded_rader::<f32>(n, 4), padded);
        assert_eq!(prefer_padded_rader::<f32>(n, 8), padded);
        // Packed Rader handles 173.
        assert_eq!(prefer_padded_rader::<f64>(n, 4), padded && n != 173);
        assert_eq!(prefer_padded_rader::<f64>(n, 2), padded);
    }
}

#[test]
fn staged_scope() {
    for n in 1..=MAX_LEN {
        for (lanes, scalar) in [(4, 4), (2, 8), (8, 4), (4, 8)] {
            if is_prime(n) || factorize(n).len < 2 {
                assert!(!prefer_staged(n, lanes, scalar));
            }
        }
    }
    let x86 = cfg!(target_arch = "x86_64");
    let arm = cfg!(target_arch = "aarch64");
    assert!(prefer_staged(201, 1, 4));
    assert_eq!(prefer_staged(128, 4, 8), x86 && crate::simd::USE_FMA);
    for n in [74, 148, 185] {
        assert_eq!(prefer_staged(n, 2, 8), x86 || arm);
        assert_eq!(prefer_staged(n, 8, 4), x86 || arm);
    }
    // 47 - 1 and 59 - 1 have no fast transform.
    assert_eq!(prefer_staged(94, 2, 8), arm);
    assert_eq!(prefer_staged(118, 2, 8), arm);
    for n in [58, 62, 87, 93] {
        assert_eq!(prefer_staged(n, 2, 8), x86);
        assert!(!prefer_staged(n, 4, 4));
    }
    assert_eq!(prefer_staged(145, 4, 4), arm);
    assert!(!prefer_staged(145, 2, 8));
}

#[cfg(test)]
mod rader_planner_tests {
    use super::{supports_rader, Algorithm, FftPlan};

    #[test]
    fn interleaved_rader_scope() {
        for n in 1..=super::MAX_LEN {
            let slot = super::RADER_PLANS.slot[n];
            let packed = cfg!(any(target_arch = "x86_64", target_arch = "aarch64"))
                && matches!(n, 149 | 173);
            let eligible =
                packed || (n >= 17 && super::is_prime(n) && super::interleaved::supports(n - 1));
            assert_eq!(slot != usize::MAX, eligible);
            if eligible {
                assert_eq!(super::RADER_PLANS.inner[slot] + 1, n);
            }
            for lanes in [1, 2, 4, 8] {
                let single = super::prefer_interleaved_rader::<f32>(n, lanes);
                let double = super::prefer_interleaved_rader::<f64>(n, lanes);
                if lanes == 1 || !eligible {
                    assert!(!single && !double);
                } else if packed {
                    assert!(!single && double);
                } else {
                    assert_eq!(single, double);
                }
            }
        }
        for n in [61, 73, 109, 137, 181, 199] {
            assert!(super::prefer_interleaved_rader::<f32>(n, 4));
        }
        assert!(!super::prefer_interleaved_rader::<f64>(17, 4));
    }

    #[test]
    fn selects_smooth_prime_lengths_only() {
        for n in [
            17, 19, 23, 29, 31, 37, 41, 43, 61, 67, 71, 73, 89, 97, 101, 109, 113, 127, 151, 163,
            181, 193, 197, 199,
        ] {
            assert!(supports_rader(n), "size {n}");
        }
        for n in [1, 16, 21, 103, 107, 157] {
            assert!(!supports_rader(n), "size {n}");
        }
        macro_rules! check_large_prime {
            ($n:literal) => {
                assert!(
                    matches!(FftPlan::<$n, false>::algorithm::<f64>(), Algorithm::Rader),
                    "f64 size {}",
                    $n
                );
                assert!(
                    !matches!(FftPlan::<$n, true>::algorithm::<f32>(), Algorithm::Rader),
                    "f32 size {}",
                    $n
                );
            };
        }
        check_large_prime!(163);
        check_large_prime!(181);
        check_large_prime!(193);
        check_large_prime!(197);
        check_large_prime!(199);

        assert!(!matches!(
            FftPlan::<109, false>::algorithm::<f64>(),
            Algorithm::Rader
        ));
        assert!(matches!(
            FftPlan::<103, false>::algorithm::<f32>(),
            Algorithm::OddButterfly
        ));
    }
}

#[cfg(test)]
mod planner_tests {
    #[test]
    fn odd_kernel_boundary() {
        use super::{Algorithm, FftPlan, OddButterfly};
        assert!(matches!(
            FftPlan::<9, false>::ALGORITHM,
            Algorithm::OddButterfly
        ));
        const {
            assert!(OddButterfly::<9>::SUPPORTED);
            assert!(OddButterfly::<15>::SUPPORTED);
            assert!(!OddButterfly::<17>::SUPPORTED);
        }
    }

    #[test]
    fn standalone_inverse_scope() {
        use super::FftPlan;
        let x86 = cfg!(target_arch = "x86_64");
        let arm = cfg!(all(
            target_arch = "aarch64",
            any(target_os = "macos", target_os = "linux")
        ));
        fn check<const N: usize>(single: bool, double: bool) {
            assert!(!FftPlan::<N, false>::swap_inverse_pairs::<f32>());
            assert!(!FftPlan::<N, false>::swap_inverse_pairs::<f64>());
            assert_eq!(FftPlan::<N, true>::swap_inverse_pairs::<f32>(), single);
            assert_eq!(FftPlan::<N, true>::swap_inverse_pairs::<f64>(), double);
        }
        check::<3>(arm, x86);
        check::<5>(arm, false);
        check::<7>(arm, false);
        check::<9>(arm || x86, arm || x86);
        check::<11>(x86, x86);
        check::<13>(x86, false);
        check::<17>(false, false);
    }

    #[test]
    fn standalone_row_scope() {
        use super::FftPlan;
        let linux_arm = cfg!(all(target_arch = "aarch64", target_os = "linux"));
        let apple = cfg!(all(target_arch = "aarch64", target_os = "macos"));
        let inverse = cfg!(target_arch = "x86_64") || linux_arm || apple;
        assert_eq!(
            FftPlan::<5, false>::direct_row::<f32>(),
            cfg!(target_arch = "x86_64")
        );
        assert_eq!(FftPlan::<5, true>::direct_row::<f64>(), inverse);
        let unfused_x86 = cfg!(all(target_arch = "x86_64", not(target_feature = "fma")));
        assert_eq!(
            FftPlan::<5, false>::direct_row::<f64>(),
            apple || unfused_x86
        );
        assert_eq!(FftPlan::<7, true>::direct_row::<f64>(), inverse);
        assert_eq!(
            FftPlan::<7, false>::direct_row::<f64>(),
            linux_arm || apple || unfused_x86
        );
        assert!(FftPlan::<6, true>::direct_row::<f32>());
        assert!(FftPlan::<6, false>::direct_row::<f64>());
        assert_eq!(FftPlan::<7, false>::direct_row::<f32>(), unfused_x86);
        fn check<const N: usize>(expected: bool) {
            assert_eq!(FftPlan::<N, false>::direct_row::<f32>(), expected);
            assert_eq!(FftPlan::<N, true>::direct_row::<f32>(), expected);
            assert_eq!(FftPlan::<N, false>::direct_row::<f64>(), expected);
            assert_eq!(FftPlan::<N, true>::direct_row::<f64>(), expected);
        }
        check::<3>(unfused_x86);
        check::<9>(unfused_x86);
        check::<11>(false);
        check::<13>(false);
    }
}
