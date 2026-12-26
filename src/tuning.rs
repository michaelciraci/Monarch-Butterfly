//! Choices that follow timings on particular CPUs instead of a general rule.
use crate::factors::is_prime;
use crate::planner::Route;
use crate::{Complex, FftScalar, Vector};

/// One column at a time reduces register pressure for SSE2 f64.
/// The general kernel took up to 29% longer on Intel.
pub(crate) const fn sse2_single(n: usize, lanes: usize) -> bool {
    cfg!(target_arch = "x86_64") && lanes == 2 && n > 64 && n != 128
}

/// On SSE2, these products of 47 or 59 run faster across lanes.
/// At length 188 the staged kernel took 1.3 to 1.7 times as long on Intel.
pub(crate) const fn sse2_packed(n: usize, lanes: usize, scalar: usize) -> bool {
    cfg!(target_arch = "x86_64") && lanes * scalar == 16 && matches!(n, 141 | 177 | 188)
}

/// When three passes beat two for a composite with largest prime factor p.
pub(crate) const fn prefer_staged(n: usize, p: usize, lanes: usize, scalar: usize) -> bool {
    let arm = cfg!(target_arch = "aarch64");
    let sse2 = cfg!(target_arch = "x86_64") && lanes * scalar == 16;
    let columns = n / p;
    (arm && lanes == 2 && n == 128)
        || (p >= 29
            && (sse2 && scalar == 8 && columns <= 3 || arm && scalar == 4 && columns > lanes))
}

/// Rows of the two-pass kernel where the general rule is not the best on AVX.
pub(crate) const fn avx_rows(n: usize, samples: usize) -> Option<usize> {
    if !cfg!(target_feature = "avx") {
        return None;
    }
    match (n, samples) {
        (12 | 16 | 20 | 24 | 28, 2) => Some(2),
        (20 | 24 | 28 | 32, 4) => Some(4),
        (32, 2) => Some(4),
        (38 | 46 | 58 | 62, 2) => Some(2),
        (10, _) => Some(2),
        (30, 2) => Some(15),
        (36 | 42, 2) => Some(6),
        (192, _) => Some(24),
        _ => None,
    }
}

// Whether radix 3 trades a scale and two adds for two multiply-adds.
pub(crate) const FUSED_RADIX3: bool = crate::simd::X86_FMA;

/// Padded length of Rader's convolution.
pub(crate) const PADDED_RADER: usize = 360;

/// Choose the convolution for a prime too large for a butterfly.
pub(crate) const fn prime_route(n: usize) -> Route {
    let x86 = cfg!(target_arch = "x86_64");
    let fma = crate::simd::X86_FMA;
    // With FMA the direct kernel is as fast as padding.
    if x86 && !fma && matches!(n, 167 | 179) {
        return Route::PaddedRader;
    }
    let first = if !x86 {
        61
    } else if fma {
        53
    } else {
        37
    };
    // Rader needs a fast transform of length n - 1.
    if n >= first && !is_prime(n / 2) {
        Route::Rader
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
