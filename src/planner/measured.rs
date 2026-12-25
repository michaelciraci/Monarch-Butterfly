//! Choices that follow timings on particular CPUs instead of a general rule.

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

// f32 only, since four lanes of f64 need AVX. This was measured when the
// scalar tail still called fmaf, and has not been timed against the cheaper
// tail.
pub(crate) const fn overlap_prime_tail(lanes: usize) -> bool {
    cfg!(target_arch = "x86_64") && lanes == 4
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
