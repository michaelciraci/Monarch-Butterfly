//! Compile-time dispatch. [`route`] names the kernel for every length.
//!
//! With vectors, the largest prime factor P of the length N decides almost
//! everything up to 200:
//!
//! | N | Route |
//! |---|---|
//! | 1, 2, 4, 6 | a small butterfly |
//! | composite from 10 to 24 but 16 and 22, if a register holds one sample | `DirectRow` |
//! | other composite, P up to 31 | `TwoPass` |
//! | composite, P from 37 | `Staged` |
//! | 9, and primes up to 31 | `Broadcast` if its bins fit in six registers |
//! | other primes, 17 to 31 | `SplitPrime`, or `Cyclic` for the last on x86 |
//! | prime, from 37 | `Rader`, or `Cyclic` if (N - 1) / 2 is prime too |
//!
//! Rader starts at 61 on ARM, 53 with FMA and 37 on other x86. `tests.rs` checks this pattern and
//! lists the exceptions of each backend. Choices that follow timings on
//! particular CPUs are in [`measured`].
use crate::butterflies::has_butterfly;
use crate::factors::{factorize, is_prime, smallest_factor};
use crate::fallback::{CooleyTukey, Split};
use crate::primes::good_thomas::{good_thomas_pair, twice_prime};
use crate::primes::{broadcast, cyclic, OddButterfly, PrimeButterfly, Rader};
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
    /// One butterfly from the shared catalogue, for short lengths.
    DirectRow,
    /// Two butterflies with a transpose in between.
    TwoPass,
    /// Primes as a cyclic convolution of length N - 1.
    Rader,
    /// The same, at a longer convenient length.
    PaddedRader,
    /// Primes directly, with compact coefficient tables.
    Cyclic,
    /// Twice a prime, for targets without vectors.
    GoodThomas,
    /// Three or four times a prime.
    Packed,
    /// Odd lengths with a few symmetric pairs, for targets without vectors.
    SmallOdd,
    /// 9 and short primes, with several bins in each register.
    Broadcast,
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
        && crate::staged::plan(N, crate::staged::lanes::<T>(N), size_of::<Complex<T>>()).is_some()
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
    // Two passes take longer for 9, and less time for the other odd composites.
    if (is_prime(N) || N == 9) && broadcast::supports::<T>(N) {
        return Route::Broadcast;
    }
    // Eight lanes took longer than the scalar code for 4.
    if N == 6 || N == 4 && matches!(lanes, 2 | 4) || prefer_direct_row(N, lanes) {
        return Route::DirectRow;
    }
    if prefer_padded_rader(N, lanes) {
        return Route::PaddedRader;
    }
    if prefer_cyclic(N, lanes) {
        return Route::Cyclic;
    }
    if matches!(lanes, 2 | 4 | 8) && two_pass::supports(N) {
        return Route::TwoPass;
    }
    if prefer_rader(N, lanes) {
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

pub(crate) type Kernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N]);

// Choosing the function in const evaluation instantiates that one only.
pub(crate) const fn kernel<const N: usize, const INVERSE: bool, T: FftScalar>() -> Kernel<T, N> {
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
        Route::TwoPass => two_pass::apply::<T, N, INVERSE>,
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
        Route::Broadcast => broadcast::run::<T, N, INVERSE>,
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

/// Transforms exactly N samples.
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

/// Transforms every block of N samples. A single block skips the loop, which
/// takes longer than the shortest transforms.
#[inline(always)]
pub(crate) fn transform_all<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    if input.len() == N && output.len() == N {
        transform::<N, INVERSE, T>(input, output);
    } else {
        blocks::<N, INVERSE, T>(input, output);
    }
}

/// Checks both lengths before writing. Running one transform per SIMD lane
/// instead was slower for most lengths, because blocks need a transpose at both
/// ends.
#[inline(never)]
fn blocks<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    assert!(
        input.len() == output.len(),
        "input and output must have the same length"
    );
    let (input, rest) = input.as_chunks::<N>();
    assert!(
        rest.is_empty(),
        "input length must be a multiple of the FFT size"
    );
    let run = const { kernel::<N, INVERSE, T>() };
    for (input, output) in input.iter().zip(output.as_chunks_mut::<N>().0) {
        run(input, output);
    }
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

/// Whether one butterfly runs the whole length. That wastes no lanes if a register
/// holds one sample. Two passes were faster for 16.
const fn prefer_direct_row(n: usize, lanes: usize) -> bool {
    lanes == 2 && n >= 10 && n <= 24 && n != 16 && !is_prime(n) && has_butterfly(n)
}

const fn prefer_direct_odd(n: usize) -> bool {
    let plan = factorize(n);
    // Account for the fixed recursive and scratch-buffer overhead in the
    // mixed-radix path when comparing it with the direct symmetric kernel.
    n * n <= n * plan.radix_sum() + 32 * plan.len
}

/// Whether a prime should use Rader's convolution of length N - 1. That needs
/// two fast transforms, which twice a prime does not have. The first length
/// follows timings, since faster direct sums pay off for longer.
const fn prefer_rader(n: usize, lanes: usize) -> bool {
    let first = if !cfg!(target_arch = "x86_64") {
        61
    } else if crate::simd::USE_FMA {
        53
    } else {
        37
    };
    matches!(lanes, 2 | 4 | 8) && n >= first && is_prime(n) && !is_prime(n / 2)
}

/// Whether to use Rader with a longer convolution. FMA makes the direct kernel
/// as fast.
const fn prefer_padded_rader(n: usize, lanes: usize) -> bool {
    cfg!(target_arch = "x86_64")
        && !crate::simd::USE_FMA
        && matches!(lanes, 2 | 4 | 8)
        && matches!(n, 167 | 179)
}

/// Whether a prime should use the compact direct kernel. It beats the plain
/// symmetric kernel at every length it supports, so only Rader competes.
const fn prefer_cyclic(n: usize, lanes: usize) -> bool {
    supports_cyclic(n) && matches!(lanes, 2 | 4 | 8) && !prefer_rader(n, lanes)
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
