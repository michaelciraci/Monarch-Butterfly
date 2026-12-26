//! Compile-time dispatch. [`route`] names the kernel for every length.
//!
//! With vectors, the largest prime factor P of the length N decides almost
//! everything up to 200:
//!
//! | N | Route |
//! |---|---|
//! | up to 7, and 9, 11, 13 | a small butterfly |
//! | composite, P up to 31 | `TwoPass` |
//! | composite, P from 37 | `Staged` |
//! | prime, 17 to 31 | `SplitPrime` |
//! | prime, from 37 | `Cyclic`, or `Rader` if N - 1 has small factors |
//!
//! Rader starts at 61, or at 181 with FMA. `tests.rs` checks this pattern and
//! lists the exceptions of each backend. Choices that follow timings on
//! particular CPUs are in [`measured`].
use crate::factors::{factorize, is_prime, smallest_factor};
use crate::fallback::{CooleyTukey, Split};
use crate::primes::good_thomas::{good_thomas_pair, twice_prime};
use crate::primes::{cyclic, OddButterfly, PrimeButterfly, Rader};
use crate::{two_pass, Complex, FftScalar, SimdBackend, MAX_LEN};

mod measured;
#[cfg(test)]
mod tests;

pub(crate) use measured::*;

/// The kernel that runs a standalone transform.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
#[cfg_attr(not(target_arch = "x86_64"), allow(dead_code))]
pub(crate) enum Route {
    /// One pass per radix, for long transforms and large prime factors.
    Staged,
    /// One butterfly from the shared catalogue.
    DirectRow,
    /// Two butterflies with a transpose in between.
    TwoPass,
    /// Primes as a cyclic convolution of length N - 1.
    Rader,
    /// The same, padded with zeros to a convenient length.
    PaddedRader,
    /// Primes directly, with compact coefficient tables.
    Cyclic,
    /// Twice a prime, for targets without vectors.
    GoodThomas,
    /// Three or four times a prime.
    Packed,
    /// Odd lengths with a few symmetric pairs.
    SmallOdd,
    /// The inverse of `SmallOdd`, as a forward transform of swapped pairs.
    SwappedOdd,
    /// Length 1.
    Identity,
    /// Primes with real and imaginary samples in separate arrays.
    SplitPrime,
    /// Rader in separate arrays. Only for targets without vectors.
    SplitRader,
    /// Everything else.
    CooleyTukey,
}

/// Whether the staged engine runs this length.
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
pub(crate) const fn is_staged<T: FftScalar, const N: usize>() -> bool {
    prefer_staged(N, T::Simd::LANES, size_of::<T>())
        && crate::staged::plan(N, crate::staged::lanes::<T>(), size_of::<Complex<T>>()).is_some()
}

#[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
const fn is_staged<T: FftScalar, const N: usize>() -> bool {
    false
}

/// Chooses the kernel. The first rule that applies wins.
pub(crate) const fn route<const N: usize, const INVERSE: bool, T: FftScalar>() -> Route {
    let lanes = T::Simd::LANES;
    if is_staged::<T, N>() {
        return Route::Staged;
    }
    if direct_row::<T>(N, INVERSE) {
        return Route::DirectRow;
    }
    if prefer_padded_rader::<T>(N, lanes) {
        return Route::PaddedRader;
    }
    if prefer_cyclic::<T>(N, lanes) {
        return Route::Cyclic;
    }
    if matches!(lanes, 2 | 4 | 8) && two_pass::supports(N) {
        return Route::TwoPass;
    }
    if prefer_interleaved_rader::<T>(N, lanes) {
        return Route::Rader;
    }
    if twice_prime(N) {
        return Route::GoodThomas;
    }
    // The tested scalar, NEON, and SSE2 backends favored Rader for this large
    // f64 family; smaller lengths and f32 did not consistently benefit.
    if T::PREFER_LARGE_RADER && N >= 160 && supports_rader(N) {
        return Route::SplitRader;
    }
    if N == 1 {
        return Route::Identity;
    }
    if N % 2 == 1 && (is_prime(N) || prefer_direct_odd(N)) {
        return if !OddButterfly::<N>::SUPPORTED {
            Route::SplitPrime
        } else if INVERSE && swap_inverse_pairs(N, size_of::<T>()) {
            Route::SwappedOdd
        } else {
            Route::SmallOdd
        };
    }
    #[cfg(target_arch = "x86_64")]
    if two_pass::packed::supports(N) {
        return Route::Packed;
    }
    Route::CooleyTukey
}

type Kernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N]);

// Choosing the function in const evaluation instantiates that one only.
const fn kernel<const N: usize, const INVERSE: bool, T: FftScalar>() -> Kernel<T, N> {
    assert!(N >= 1, "FFT length must be at least 1");
    assert!(
        N <= MAX_LEN || is_staged::<T, N>(),
        "unsupported FFT length: above 200, only f32 and f64 on AArch64 and x86-64, \
         and a few lengths with large prime factors are missing"
    );
    match route::<N, INVERSE, T>() {
        #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
        Route::Staged => staged::<N, INVERSE, T>,
        #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
        Route::Staged => unreachable!(),
        Route::DirectRow => two_pass::direct::<T, N, INVERSE>,
        Route::TwoPass => two_pass::apply::<T, N, INVERSE, false>,
        Route::Rader => Rader::<N, INVERSE>::run::<T>,
        Route::Cyclic => |input, output| cyclic::run::<T, N, INVERSE>(input, output),
        #[cfg(target_arch = "x86_64")]
        Route::PaddedRader => Rader::<N, INVERSE>::run_padded::<T>,
        Route::GoodThomas => good_thomas::<N, INVERSE, T>,
        #[cfg(target_arch = "x86_64")]
        Route::Packed => packed::<N, INVERSE, T>,
        #[cfg(not(target_arch = "x86_64"))]
        Route::PaddedRader | Route::Packed => unreachable!(),
        Route::SmallOdd => small_odd::<N, INVERSE, T>,
        Route::SwappedOdd => swapped_odd::<N, T>,
        Route::Identity => identity::<N, T>,
        Route::SplitPrime => split_prime::<N, INVERSE, T>,
        Route::SplitRader => split_rader::<N, INVERSE, T>,
        Route::CooleyTukey => cooley_tukey::<N, INVERSE, T>,
    }
}

#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
#[inline(always)]
fn staged<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    crate::staged::transform::<T, N, INVERSE>(input, output)
}

// Plain functions, so that LLVM decides whether to inline these kernels.
// Always inlining them, or naming them directly above, changed their code.
fn good_thomas<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    good_thomas_pair::<T, N, INVERSE>(input, output)
}

#[cfg(target_arch = "x86_64")]
fn packed<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let run = const { two_pass::packed::kernel::<T, N, INVERSE>().expect("a packed length") };
    run(input, output)
}

fn small_odd<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    OddButterfly::<N>::apply::<INVERSE, T>(input, output)
}

fn swapped_odd<const N: usize, T: FftScalar>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    OddButterfly::<N, true>::apply::<false, T>(input, output)
}

fn identity<const N: usize, T: FftScalar>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
    *output = *input;
}

fn split_prime<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    PrimeButterfly::<T, N, INVERSE>::split(Split::from_complex(input)).write_complex(output)
}

fn split_rader<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    Rader::<N, INVERSE>::split(Split::from_complex(input)).write_complex(output)
}

fn cooley_tukey<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    CooleyTukey::<N, INVERSE>::split(Split::from_complex(input)).write_complex(output)
}

#[inline(always)]
pub(crate) fn transform<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    let run = const { kernel::<N, INVERSE, T>() };
    let input: &[_; N] = input.try_into().expect("input length must match FFT size");
    let output: &mut [_; N] = output
        .try_into()
        .expect("output length must match FFT size");
    run(input, output)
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
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64", test))]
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
    let arm = cfg!(target_arch = "aarch64");
    let sse2 = cfg!(target_arch = "x86_64") && lanes * scalar == 16;
    if p >= 37 {
        return arm || lanes * scalar >= 32 || (sse2 && !sse2_packed(n));
    }
    // Only few columns gain in f64 on SSE2. In f32 on ARM, the older plans
    // have to split more than one vector of columns.
    p >= 29 && (sse2 && scalar == 8 && columns <= 3 || arm && scalar == 4 && columns > lanes)
}

const fn prefer_direct_odd(n: usize) -> bool {
    let plan = factorize(n);
    // Account for the fixed recursive and scratch-buffer overhead in the
    // mixed-radix path when comparing it with the direct symmetric kernel.
    n * n <= n * plan.radix_sum() + 32 * plan.len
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

/// Whether Rader's algorithm has an inner transform for each prime length.
pub(crate) const HAS_RADER: [bool; MAX_LEN + 1] = {
    let mut has = [false; MAX_LEN + 1];
    let mut n = 17;
    while n <= MAX_LEN {
        has[n] = is_prime(n) && rader_inner(n - 1).is_some();
        n += 2;
    }
    has
};

const fn prefer_interleaved_rader<T: FftScalar>(n: usize, lanes: usize) -> bool {
    if !matches!(lanes, 2 | 4 | 8) || !HAS_RADER[n] {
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
const fn prefer_padded_rader<T: FftScalar>(n: usize, lanes: usize) -> bool {
    cfg!(target_arch = "x86_64")
        && matches!(n, 167 | 173 | 179)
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

/// The two transforms of length N - 1 inside Rader's algorithm. They only use
/// kernels that never lead to another Rader transform.
pub(crate) struct InnerFft<const N: usize, const INVERSE: bool>;

impl<const N: usize, const INVERSE: bool> InnerFft<N, INVERSE> {
    #[inline(always)]
    pub(crate) fn apply<T: FftScalar>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
        if const { outline_rader_inner::<T>(N) } {
            Self::outlined(input, output)
        } else {
            Self::run(input, output)
        }
    }

    #[inline(never)]
    fn outlined<T: FftScalar>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
        Self::run(input, output)
    }

    #[inline(always)]
    fn run<T: FftScalar>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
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
}
