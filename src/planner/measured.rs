//! Choices that follow timings on particular CPUs instead of a general rule.
/// Whether two passes run one column at a time. Only f64 on SSE2 does, where 16
/// registers of one sample each are too few for longer unrolled passes.
#[cfg(any(target_arch = "x86_64", test))]
pub(crate) const fn sse2_single(n: usize, lanes: usize) -> bool {
    cfg!(target_arch = "x86_64") && lanes == 2 && n > 64 && n != 128
}

// SSE2 only. Three rows beat the staged engine until Rader takes over the long
// columns at 61. With four rows only 188 gained, by a third or more.
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64", test))]
pub(super) const fn sse2_packed(n: usize) -> bool {
    n == 188 || (n.is_multiple_of(3) && n / 3 < 61)
}

/// Rows of the two-pass kernel on AVX where the general rule is not the best.
/// Registers hold `samples` each.
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
pub(crate) const fn avx_rows(n: usize, samples: usize) -> Option<usize> {
    if !cfg!(target_feature = "avx") {
        return None;
    }
    match (n, samples) {
        // One register of rows leaves no lanes unused.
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

// f32 only, since four lanes of f64 need AVX. This was measured when the
// scalar tail still called fmaf, and has not been timed against the cheaper
// tail.
pub(crate) const fn overlap_prime_tail(lanes: usize) -> bool {
    cfg!(target_arch = "x86_64") && lanes == 4
}

// With hardware FMA, two independent multiply-adds beat a scale and two adds.
// NEON varied by CPU and keeps the latter.
pub(crate) const FUSED_RADIX3: bool = crate::simd::USE_FMA;

/// Length of the longer Rader convolution for x86 without FMA.
#[cfg(target_arch = "x86_64")]
pub(crate) const PADDED_RADER: usize = 360;
