//! Choices that follow timings on particular CPUs instead of a general rule.
use crate::{FftScalar, SimdBackend};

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

// SSE2 only. Three rows beat the staged engine until Rader takes over the long
// columns at 61. With four rows only 188 gained, by a third or more.
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64", test))]
pub(super) const fn sse2_packed(n: usize) -> bool {
    n == 188 || (n.is_multiple_of(3) && n / 3 < 61)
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

/// Inner length of the zero-padded Rader transform for x86 without FMA.
#[cfg(target_arch = "x86_64")]
pub(crate) const PADDED_RADER: usize = 360;

// Standalone odd transforms only. Swapping each non-DC input pair
// lets the inverse reuse the forward arithmetic and output order.
pub(super) const fn swap_inverse_pairs(n: usize, scalar: usize) -> bool {
    let single = scalar == 4;
    if cfg!(target_arch = "x86_64") {
        matches!(n, 9 | 11) || (single && n == 13) || (!single && n == 3)
    } else if cfg!(all(
        target_arch = "aarch64",
        any(target_os = "macos", target_os = "linux")
    )) {
        n == 9 || (single && matches!(n, 3 | 5 | 7))
    } else {
        false
    }
}

/// Whether one shared butterfly beats the kernels for small odd lengths.
pub(super) const fn direct_row<T: FftScalar>(n: usize, inverse: bool) -> bool {
    // The direct f64 row was consistently faster for inverse 5 and 7.
    // Forward 7 was also faster on Linux ARM, but varied across x86 CPUs.
    let x86 = cfg!(target_arch = "x86_64");
    let arm = cfg!(all(target_arch = "aarch64", target_os = "linux"));
    let apple = cfg!(all(target_arch = "aarch64", target_os = "macos"));
    let measured = (inverse && (x86 || arm)) || (n == 7 && arm);
    // Without hardware FMA, the shared rows beat the scalar odd butterfly
    // through 9 points. From 11 the scalar loop wins, by half in f64.
    let unfused_x86 = x86 && !cfg!(target_feature = "fma");
    n == 6
        || (unfused_x86 && matches!(n, 3 | 5 | 7 | 9))
        || (n == 5 && x86 && T::PREFER_DIRECT_FIVE)
        || (matches!(n, 5 | 7) && T::PREFER_DIRECT_ODD_F64 && (measured || apple))
}

// `inner` is one less than the outer prime. AVX and AVX+FMA use eight
// lanes for f32 and four for f64. Select each precision independently.
pub(super) const fn outline_rader_inner<T: FftScalar>(inner: usize) -> bool {
    if cfg!(target_arch = "aarch64") {
        return true;
    }
    if !cfg!(target_arch = "x86_64") {
        return false;
    }
    match (T::Simd::LANES, size_of::<T>()) {
        (2, 8) => sse2_rader_columns(inner, 2),
        (8, 4) => matches!(inner, 88 | 96 | 112 | 180 | 192),
        (4, 8) => matches!(inner, 96 | 138 | 162 | 180 | 192),
        _ => false,
    }
}
