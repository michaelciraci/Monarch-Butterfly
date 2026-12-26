//! Choices that follow timings on particular CPUs instead of a general rule.
/// Whether two passes run one column at a time. Only f64 on SSE2 does, where 16
/// registers of one sample each are too few for longer unrolled passes.
pub(crate) const fn sse2_single(n: usize, lanes: usize) -> bool {
    cfg!(target_arch = "x86_64") && lanes == 2 && n > 64 && n != 128
}

// SSE2 only. Three rows beat the staged engine until Rader takes over the long
// columns at 61. With four rows only 188 gained, by a third or more.
pub(super) const fn sse2_packed(n: usize) -> bool {
    n == 188 || (n.is_multiple_of(3) && n / 3 < 61)
}

/// NEON only. In f64, the 128 samples between two passes do not fit in registers,
/// and three passes through the output took 10% less time.
pub(super) const fn neon_staged(n: usize, lanes: usize) -> bool {
    cfg!(target_arch = "aarch64") && lanes == 2 && n == 128
}

/// Rows of the two-pass kernel on AVX where the general rule is not the best.
/// Registers hold `samples` each.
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

// With hardware FMA, two independent multiply-adds beat a scale and two adds.
// NEON varied by CPU and keeps the latter.
pub(crate) const FUSED_RADIX3: bool = crate::simd::USE_FMA;

/// Length of the longer Rader convolution for x86 without FMA.
pub(crate) const PADDED_RADER: usize = 360;
