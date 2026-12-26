//! Compile-time dispatch. [`route`] names the kernel for every length.
//!
//! The largest prime factor P of the length N decides almost everything up to
//! 200. The first row that applies wins:
//!
//! | N | Route |
//! |---|---|
//! | 9, and primes up to 31 | `Broadcast`, if a register holds enough bins |
//! | 2, 4, 6, and up to 31 if a register holds one sample or less | `Butterfly` |
//! | other composite, P up to 31 | `TwoPass` |
//! | composite, P from 37 | `Staged` |
//! | prime, from 37 | `Rader`, or `Cyclic` if (N - 1) / 2 is prime too |
//!
//! Rader starts at 53 with FMA, 37 on other x86 and 61 elsewhere. Targets without
//! vectors use `Staged` in place of `TwoPass`. `tests.rs` checks this pattern and
//! lists the exceptions of each backend. Choices that follow timings on
//! particular CPUs are in [`measured`].
use crate::butterflies::{self, has_butterfly};
use crate::factors::{factorize, is_prime};
use crate::primes::{broadcast, cyclic, Rader};
use crate::{staged, two_pass, Complex, FftScalar, SimdBackend, MAX_LEN};

mod measured;
#[cfg(test)]
mod tests;

pub(crate) use measured::*;

/// The kernel that runs a standalone transform.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(crate) enum Route {
    /// Length 1.
    Identity,
    /// 9 and short primes, with several bins in each register.
    Broadcast,
    /// One butterfly from the shared catalogue.
    Butterfly,
    /// Two butterflies with a transpose in between.
    TwoPass,
    /// One pass per radix, for long transforms and large prime factors.
    Staged,
    /// Three or four times a prime.
    Packed,
    /// Primes as a cyclic convolution of length N - 1.
    Rader,
    /// The same, at a longer convenient length.
    PaddedRader,
    /// Primes directly, with compact coefficient tables.
    Cyclic,
}

/// Whether the staged engine runs this length.
pub(crate) const fn is_staged<T: FftScalar, const N: usize>() -> bool {
    prefer_staged(N, T::Simd::LANES, size_of::<T>())
        && staged::plan(N, staged::lanes::<T>(N), size_of::<Complex<T>>()).is_some()
}

/// Chooses the kernel. The first rule that applies wins.
pub(crate) const fn route<const N: usize, T: FftScalar>() -> Route {
    if N == 1 {
        Route::Identity
    } else if (is_prime(N) || N == 9) && broadcast::supports::<T>(N) {
        // Two passes take longer for 9, and less time for the other odd composites.
        Route::Broadcast
    } else if prefer_butterfly(N, T::Simd::LANES) {
        Route::Butterfly
    } else if is_staged::<T, N>() {
        Route::Staged
    } else if two_pass::supports(N) {
        Route::TwoPass
    } else if prefer_padded_rader(N) {
        Route::PaddedRader
    } else if prefer_rader(N) {
        Route::Rader
    } else if is_prime(N) {
        Route::Cyclic
    } else if two_pass::packed::supports(N) {
        Route::Packed
    } else {
        panic!("no kernel for this length")
    }
}

pub(crate) type Kernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N]);

// Choosing the function in const evaluation instantiates that one only.
pub(crate) const fn kernel<const N: usize, const INVERSE: bool, T: FftScalar>() -> Kernel<T, N> {
    assert!(N >= 1, "FFT length must be at least 1");
    assert!(
        N <= MAX_LEN || is_staged::<T, N>(),
        "unsupported FFT length: a few above 44,000 with several large prime factors are missing"
    );
    match route::<N, T>() {
        Route::Identity => identity::<N, T>,
        Route::Broadcast => broadcast::run::<T, N, INVERSE>,
        Route::Butterfly => butterflies::transform::<T, N, INVERSE>,
        Route::TwoPass => two_pass::apply::<T, N, INVERSE>,
        Route::Staged => staged::<N, INVERSE, T>,
        Route::Packed => packed::<N, INVERSE, T>,
        Route::Rader => Rader::<N, INVERSE>::run::<T>,
        Route::PaddedRader => Rader::<N, INVERSE>::run_padded::<T>,
        Route::Cyclic => |input, output| cyclic::run::<T, N, INVERSE>(input, output),
    }
}

fn identity<const N: usize, T: FftScalar>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
    *output = *input;
}

#[inline(always)]
fn staged<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    staged::transform::<T, N, INVERSE>(input, output)
}

// A plain function, so that LLVM decides whether to inline the kernel.
fn packed<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let run = const { two_pass::packed::kernel::<T, N, INVERSE>().expect("a packed length") };
    run(input, output)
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

/// Whether one butterfly runs the whole length. That wastes no lanes if a
/// register holds one sample, or one part of it.
const fn prefer_butterfly(n: usize, lanes: usize) -> bool {
    matches!(n, 2 | 4 | 6)
        || match lanes {
            1 => has_butterfly(n),
            // Two passes were faster for 16 and for the longer composites.
            2 => has_butterfly(n) && n >= 10 && n != 16 && (n <= 24 || is_prime(n)),
            _ => false,
        }
}

/// Whether the staged engine runs this length. Above `MAX_LEN` nothing else
/// can, and without vectors nothing else joins butterflies. Otherwise, the
/// engine runs a large prime factor P one column at a time in its own kernel.
/// That beats vectors of columns once P is large enough.
/// `lanes` is the number of scalars in a vector, of `scalar` bytes each.
pub(crate) const fn prefer_staged(n: usize, lanes: usize, scalar: usize) -> bool {
    if n > MAX_LEN {
        return true;
    }
    let plan = factorize(n);
    if plan.len < 2 {
        return false;
    }
    if lanes == 1 || neon_staged(n, lanes) {
        return true;
    }
    let p = plan.factors[plan.len - 1];
    let columns = n / p;
    let arm = cfg!(target_arch = "aarch64");
    let sse2 = cfg!(target_arch = "x86_64") && lanes * scalar == 16;
    if p >= 37 {
        return !(sse2 && sse2_packed(n));
    }
    // Only few columns gain in f64 on SSE2. In f32 on ARM, the older plans
    // have to split more than one vector of columns.
    p >= 29 && (sse2 && scalar == 8 && columns <= 3 || arm && scalar == 4 && columns > lanes)
}

/// Whether a prime should use Rader's convolution of length N - 1. That needs
/// two fast transforms, which twice a prime does not have. The first length
/// follows timings, since faster direct sums pay off for longer.
const fn prefer_rader(n: usize) -> bool {
    let first = if !cfg!(target_arch = "x86_64") {
        61
    } else if crate::simd::USE_FMA {
        53
    } else {
        37
    };
    n >= first && is_prime(n) && !is_prime(n / 2)
}

/// Whether to use Rader with a longer convolution. FMA makes the direct kernel
/// as fast.
const fn prefer_padded_rader(n: usize) -> bool {
    cfg!(target_arch = "x86_64") && !crate::simd::USE_FMA && matches!(n, 167 | 179)
}
