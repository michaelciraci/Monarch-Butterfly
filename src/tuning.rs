//! Choices that follow timings on particular CPUs instead of a general rule.

/// One column at a time reduces register pressure for SSE2 f64.
/// The general kernel took up to 29% longer on x86.
pub(crate) const fn sse2_single(n: usize, lanes: usize) -> bool {
    cfg!(target_arch = "x86_64") && lanes == 2 && n > 64 && n != 128
}

/// Whether a butterfly that does not fill registers is faster in the second pass.
pub(crate) const fn long_second(radix: usize) -> bool {
    cfg!(target_arch = "aarch64") && radix >= 17
}

// Whether radix 3 trades a scale and two adds for two multiply-adds.
pub(crate) const FUSED_RADIX3: bool = crate::simd::X86_FMA;

/// Whether 6 and 10 do their two-point transforms first. Up to 11% faster.
pub(crate) const fn pairs_first<T>() -> bool {
    cfg!(target_arch = "x86_64") && size_of::<T>() == 4
}

/// Independent accumulators in both direct prime kernels. Each group needs
/// four registers. AArch64 has enough registers for one more group.
pub(crate) const PRIME_GROUPS: usize = if cfg!(target_arch = "aarch64") { 4 } else { 3 };
