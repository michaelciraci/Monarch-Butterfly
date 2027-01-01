//! Choices that follow timings on particular CPUs instead of a general rule.

/// One column at a time reduces register pressure for SSE2 f64.
/// The general kernel took up to 29% longer on x86.
pub(crate) const fn sse2_single(n: usize, lanes: usize) -> bool {
    crate::simd::X86 && lanes == 2 && n > 64 && n != 128
}

/// Whether a butterfly that does not fill registers is faster in the second pass.
pub(crate) const fn long_second(radix: usize) -> bool {
    crate::simd::ARM && radix >= 17
}

// Whether radix 3 trades a scale and two adds for two multiply-adds.
pub(crate) const FUSED_RADIX3: bool = crate::simd::X86_FMA;

/// Whether 6 and 10 do their two-point transforms first. Up to 11% faster.
pub(crate) const fn pairs_first<T>() -> bool {
    crate::simd::X86 && size_of::<T>() == 4
}

/// Independent accumulators in both direct prime kernels. Each group needs
/// four registers. AArch64 has enough registers for one more group.
pub(crate) const PRIME_GROUPS: usize = if crate::simd::ARM { 4 } else { 3 };

/// Pairs of bins to compute separately in the final group of a staged cyclic pass.
/// Avoiding repeated bins helps on AArch64, but slowed large radices on AVX2.
pub(crate) const fn cyclic_tail(half: usize) -> usize {
    if crate::simd::ARM {
        half % PRIME_GROUPS
    } else {
        0
    }
}
