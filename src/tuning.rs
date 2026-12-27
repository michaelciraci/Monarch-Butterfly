//! Choices that follow timings on particular CPUs instead of a general rule.
use crate::factors::is_prime;
use crate::planner::Route;
use crate::{Complex, FftScalar, Vector};

/// One column at a time reduces register pressure for SSE2 f64.
/// The general kernel took up to 29% longer on x86.
pub(crate) const fn sse2_single(n: usize, lanes: usize) -> bool {
    cfg!(target_arch = "x86_64") && lanes == 2 && n > 64 && n != 128
}

/// When three passes beat two for a composite with largest prime factor p.
pub(crate) const fn prefer_staged(n: usize, p: usize, lanes: usize, scalar: usize) -> bool {
    let arm = cfg!(target_arch = "aarch64");
    let sse2 = cfg!(target_arch = "x86_64") && lanes * scalar == 16;
    (arm && lanes == 2 && n == 128) || (sse2 && scalar == 4 && p >= 29)
}

/// Whether a butterfly that does not fill registers is faster in the second pass.
pub(crate) const fn long_second(radix: usize) -> bool {
    cfg!(target_arch = "aarch64") && radix >= 17
}

// Whether radix 3 trades a scale and two adds for two multiply-adds.
pub(crate) const FUSED_RADIX3: bool = crate::simd::X86_FMA;

/// Choose the convolution for a prime too large for a butterfly.
/// Rader is slow if (n - 1) / 2 is prime too. Padding only pays off for long ones.
pub(crate) const fn prime_route(n: usize) -> Route {
    let x86 = cfg!(target_arch = "x86_64");
    let arm = cfg!(target_arch = "aarch64");
    let first = if !x86 {
        61
    } else if crate::simd::X86_FMA {
        53
    } else {
        37
    };
    if n >= first && !is_prime(n / 2) {
        Route::Rader
    } else if n > 107 && (x86 || arm) {
        Route::PaddedRader
    } else {
        Route::Cyclic
    }
}

/// Whether to use `ComplexVector::FUSED`, from timings.
pub(crate) const fn fuse_two_pass<T: FftScalar>(n: usize) -> bool {
    if cfg!(target_arch = "aarch64") {
        n * size_of::<Complex<T>>() <= 1024
    } else {
        T::Simd::LANES == 8
    }
}

/// Whether the output holds the matrix between the passes. Tiles must not overlap
/// then. The rest follows timings.
pub(crate) const fn reuse_output(height: usize, columns: usize, samples: usize) -> bool {
    crate::simd::X86_FMA
        && samples == 2
        && height * columns > 128
        && height.is_multiple_of(samples)
        && columns <= 12
        && columns != 11
}

/// Independent accumulators in both direct prime kernels. Each group needs
/// four registers. AArch64 has enough registers for one more group.
pub(crate) const PRIME_GROUPS: usize = if cfg!(target_arch = "aarch64") { 4 } else { 3 };
