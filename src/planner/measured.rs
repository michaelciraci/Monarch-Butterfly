//! Choices that follow timings on particular CPUs instead of a general rule.
/// Whether two passes run one column at a time, to need fewer registers.
pub(crate) const fn sse2_single(n: usize, lanes: usize) -> bool {
    cfg!(target_arch = "x86_64") && lanes == 2 && n > 64 && n != 128
}

// Lengths where `Packed` beats the staged engine on SSE2. Their large primes, 47
// and 59, cannot use Rader.
pub(super) const fn sse2_packed(n: usize) -> bool {
    matches!(n, 141 | 177 | 188)
}

/// Whether three passes beat two on NEON.
pub(super) const fn neon_staged(n: usize, lanes: usize) -> bool {
    cfg!(target_arch = "aarch64") && lanes == 2 && n == 128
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
pub(crate) const FUSED_RADIX3: bool = crate::simd::USE_FMA;

/// Padded length of Rader's convolution.
pub(crate) const PADDED_RADER: usize = 360;
