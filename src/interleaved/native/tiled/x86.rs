//! The AVX implementation uses only AVX1 shuffles. Pair corresponding
//! 128-bit halves before lane-local operations so columns stay in order.
use super::{Complex, Tile};
use core::arch::x86_64::*;

#[cfg(any(feature = "simd-audit-sse2", not(target_feature = "avx")))]
impl Tile<4> for f32 {
    #[inline(always)]
    fn split(x: &[Complex<Self>; 4]) -> (__m128, __m128) {
        // SAFETY: Two unaligned SSE loads exactly cover four repr(C) pairs.
        unsafe {
            let p = x.as_ptr().cast();
            let (a, b) = (_mm_loadu_ps(p), _mm_loadu_ps(p.add(4)));
            (_mm_shuffle_ps::<0x88>(a, b), _mm_shuffle_ps::<0xdd>(a, b))
        }
    }
    #[inline(always)]
    fn join(re: __m128, im: __m128, out: &mut [Complex<Self>; 4]) {
        // SAFETY: Two unaligned stores exactly fill the four output pairs.
        unsafe {
            let p = out.as_mut_ptr().cast();
            _mm_storeu_ps(p, _mm_unpacklo_ps(re, im));
            _mm_storeu_ps(p.add(4), _mm_unpackhi_ps(re, im));
        }
    }
    #[inline(always)]
    fn transpose([mut a, mut b, mut c, mut d]: [__m128; 4]) -> [__m128; 4] {
        // SAFETY: SSE is available on x86_64.
        unsafe { _MM_TRANSPOSE4_PS(&mut a, &mut b, &mut c, &mut d) };
        [a, b, c, d]
    }
}

#[cfg(any(feature = "simd-audit-sse2", not(target_feature = "avx")))]
impl Tile<2> for f64 {
    #[inline(always)]
    fn split(x: &[Complex<Self>; 2]) -> (__m128d, __m128d) {
        // SAFETY: Two unaligned SSE2 loads exactly cover two repr(C) pairs.
        unsafe {
            let p = x.as_ptr().cast();
            let [re, im] = Self::transpose([_mm_loadu_pd(p), _mm_loadu_pd(p.add(2))]);
            (re, im)
        }
    }
    #[inline(always)]
    fn join(re: __m128d, im: __m128d, out: &mut [Complex<Self>; 2]) {
        // SAFETY: Each store writes one complete complex pair.
        unsafe {
            let p = out.as_mut_ptr().cast();
            let [a, b] = Self::transpose([re, im]);
            _mm_storeu_pd(p, a);
            _mm_storeu_pd(p.add(2), b);
        }
    }
    #[inline(always)]
    fn transpose([a, b]: [__m128d; 2]) -> [__m128d; 2] {
        // SAFETY: SSE2 is available on x86_64.
        unsafe { [_mm_unpacklo_pd(a, b), _mm_unpackhi_pd(a, b)] }
    }
}

#[cfg(all(target_feature = "avx", not(feature = "simd-audit-sse2")))]
impl Tile<8> for f32 {
    #[inline(always)]
    fn split(x: &[Complex<Self>; 8]) -> (__m256, __m256) {
        // SAFETY: AVX is enabled. The two loads cover eight repr(C) pairs.
        unsafe {
            let p = x.as_ptr().cast();
            let (a, b) = (_mm256_loadu_ps(p), _mm256_loadu_ps(p.add(8)));
            let lo = _mm256_permute2f128_ps::<0x20>(a, b);
            let hi = _mm256_permute2f128_ps::<0x31>(a, b);
            (
                _mm256_shuffle_ps::<0x88>(lo, hi),
                _mm256_shuffle_ps::<0xdd>(lo, hi),
            )
        }
    }
    #[inline(always)]
    fn join(re: __m256, im: __m256, out: &mut [Complex<Self>; 8]) {
        // SAFETY: AVX is enabled. The two stores fill eight output pairs.
        unsafe {
            let p = out.as_mut_ptr().cast();
            let lo = _mm256_unpacklo_ps(re, im);
            let hi = _mm256_unpackhi_ps(re, im);
            _mm256_storeu_ps(p, _mm256_permute2f128_ps::<0x20>(lo, hi));
            _mm256_storeu_ps(p.add(8), _mm256_permute2f128_ps::<0x31>(lo, hi));
        }
    }
    #[inline(always)]
    fn transpose([a, b, c, d, e, f, g, h]: [__m256; 8]) -> [__m256; 8] {
        // SAFETY: AVX is enabled. Transpose each 4x4 quadrant, then
        // exchange halves to join columns from the upper and lower rows.
        unsafe {
            let quad = |a, b, c, d| {
                let ab = _mm256_unpacklo_ps(a, b);
                let cd = _mm256_unpacklo_ps(c, d);
                let ba = _mm256_unpackhi_ps(a, b);
                let dc = _mm256_unpackhi_ps(c, d);
                [
                    _mm256_shuffle_ps::<0x44>(ab, cd),
                    _mm256_shuffle_ps::<0xee>(ab, cd),
                    _mm256_shuffle_ps::<0x44>(ba, dc),
                    _mm256_shuffle_ps::<0xee>(ba, dc),
                ]
            };
            let top = quad(a, b, c, d);
            let bottom = quad(e, f, g, h);
            let lo = |i: usize| _mm256_permute2f128_ps::<0x20>(top[i], bottom[i]);
            let hi = |i: usize| _mm256_permute2f128_ps::<0x31>(top[i], bottom[i]);
            [lo(0), lo(1), lo(2), lo(3), hi(0), hi(1), hi(2), hi(3)]
        }
    }
}

#[cfg(all(target_feature = "avx", not(feature = "simd-audit-sse2")))]
impl Tile<4> for f64 {
    #[inline(always)]
    fn split(x: &[Complex<Self>; 4]) -> (__m256d, __m256d) {
        // SAFETY: AVX is enabled. The two loads cover four repr(C) pairs.
        unsafe {
            let p = x.as_ptr().cast();
            let (a, b) = (_mm256_loadu_pd(p), _mm256_loadu_pd(p.add(4)));
            let lo = _mm256_permute2f128_pd::<0x20>(a, b);
            let hi = _mm256_permute2f128_pd::<0x31>(a, b);
            (_mm256_unpacklo_pd(lo, hi), _mm256_unpackhi_pd(lo, hi))
        }
    }
    #[inline(always)]
    fn join(re: __m256d, im: __m256d, out: &mut [Complex<Self>; 4]) {
        // SAFETY: AVX is enabled. The two stores fill four output pairs.
        unsafe {
            let p = out.as_mut_ptr().cast();
            let lo = _mm256_unpacklo_pd(re, im);
            let hi = _mm256_unpackhi_pd(re, im);
            _mm256_storeu_pd(p, _mm256_permute2f128_pd::<0x20>(lo, hi));
            _mm256_storeu_pd(p.add(4), _mm256_permute2f128_pd::<0x31>(lo, hi));
        }
    }
    #[inline(always)]
    fn transpose([a, b, c, d]: [__m256d; 4]) -> [__m256d; 4] {
        // SAFETY: AVX is enabled for this module's f64 implementation.
        unsafe {
            let ab = _mm256_unpacklo_pd(a, b);
            let cd = _mm256_unpacklo_pd(c, d);
            let ba = _mm256_unpackhi_pd(a, b);
            let dc = _mm256_unpackhi_pd(c, d);
            [
                _mm256_permute2f128_pd::<0x20>(ab, cd),
                _mm256_permute2f128_pd::<0x20>(ba, dc),
                _mm256_permute2f128_pd::<0x31>(ab, cd),
                _mm256_permute2f128_pd::<0x31>(ba, dc),
            ]
        }
    }
}
