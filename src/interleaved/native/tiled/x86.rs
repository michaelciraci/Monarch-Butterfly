//! The AVX implementation uses only AVX1 shuffles. Pair corresponding
//! 128-bit halves before lane-local operations so columns stay in order.
use super::{Complex, Tile};
use core::arch::x86_64::*;

impl Tile<f32, 4> for crate::simd::sse2::F32 {
    #[inline(always)]
    fn split(x: &[Complex<f32>; 4]) -> (__m128, __m128) {
        // SAFETY: Two unaligned SSE loads exactly cover four repr(C) pairs.
        unsafe {
            let p = x.as_ptr().cast();
            let (a, b) = (_mm_loadu_ps(p), _mm_loadu_ps(p.add(4)));
            (_mm_shuffle_ps::<0x88>(a, b), _mm_shuffle_ps::<0xdd>(a, b))
        }
    }
    #[inline(always)]
    fn join(re: __m128, im: __m128, out: &mut [Complex<f32>; 4]) {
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

impl Tile<f64, 2> for crate::simd::sse2::F64 {
    #[inline(always)]
    fn split(x: &[Complex<f64>; 2]) -> (__m128d, __m128d) {
        // SAFETY: Two unaligned SSE2 loads exactly cover two repr(C) pairs.
        unsafe {
            let p = x.as_ptr().cast();
            let [re, im] = Self::transpose([_mm_loadu_pd(p), _mm_loadu_pd(p.add(2))]);
            (re, im)
        }
    }
    #[inline(always)]
    fn join(re: __m128d, im: __m128d, out: &mut [Complex<f64>; 2]) {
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
impl Tile<f32, 8> for crate::simd::F32 {
    #[cfg(feature = "planner-audit-composite")]
    const ORDER: [usize; 8] = [0, 1, 4, 5, 2, 3, 6, 7];

    #[cfg(feature = "planner-audit-composite")]
    #[inline(always)]
    fn split_lanes(x: &[Complex<f32>; 8]) -> (__m256, __m256) {
        // SAFETY: AVX is enabled. The two loads cover eight repr(C) pairs.
        unsafe {
            let p = x.as_ptr().cast();
            let (a, b) = (_mm256_loadu_ps(p), _mm256_loadu_ps(p.add(8)));
            (
                _mm256_shuffle_ps::<0x88>(a, b),
                _mm256_shuffle_ps::<0xdd>(a, b),
            )
        }
    }

    #[cfg(feature = "planner-audit-composite")]
    #[inline(always)]
    fn join_lanes(re: __m256, im: __m256, out: &mut [Complex<f32>; 8]) {
        // SAFETY: AVX is enabled. The two stores fill eight output pairs.
        unsafe {
            let p = out.as_mut_ptr().cast();
            _mm256_storeu_ps(p, _mm256_unpacklo_ps(re, im));
            _mm256_storeu_ps(p.add(8), _mm256_unpackhi_ps(re, im));
        }
    }

    #[cfg(feature = "planner-audit-composite")]
    #[inline(always)]
    fn transpose_from(rows: [&__m256; 8]) -> [__m256; 8] {
        // Pair 128-bit halves while loading, which needs no shuffle port.
        // SAFETY: AVX is enabled. Each load reads one half of a vector.
        unsafe {
            let half = |i: usize, h: usize| {
                let load = |v: &__m256| _mm_loadu_ps(core::ptr::from_ref(v).cast::<f32>().add(h));
                _mm256_insertf128_ps::<1>(_mm256_castps128_ps256(load(rows[i])), load(rows[i + 4]))
            };
            let quad = |h: usize| {
                let [a, b, c, d] = [half(0, h), half(1, h), half(2, h), half(3, h)];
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
            let [a, b, c, d] = quad(0);
            let [e, f, g, h] = quad(4);
            [a, b, c, d, e, f, g, h]
        }
    }

    #[cfg(feature = "planner-audit-power-packed")]
    #[inline(always)]
    fn packed_product(x: [Complex<f32>; 4], roots: [Complex<f32>; 4]) -> [Complex<f32>; 4] {
        // SAFETY: AVX is enabled. Four repr(C) complex pairs occupy one
        // vector. FMA is used only when enabled for this backend.
        unsafe {
            let a: __m256 = core::mem::transmute(x);
            let b: __m256 = core::mem::transmute(roots);
            let re = _mm256_moveldup_ps(b);
            let cross = _mm256_mul_ps(_mm256_permute_ps::<0xb1>(a), _mm256_movehdup_ps(b));
            let y = if crate::simd::USE_FMA {
                _mm256_fmaddsub_ps(a, re, cross)
            } else {
                _mm256_addsub_ps(_mm256_mul_ps(a, re), cross)
            };
            core::mem::transmute::<__m256, [Complex<f32>; 4]>(y)
        }
    }

    #[inline(always)]
    fn split(x: &[Complex<f32>; 8]) -> (__m256, __m256) {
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
    fn join(re: __m256, im: __m256, out: &mut [Complex<f32>; 8]) {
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
impl Tile<f64, 4> for crate::simd::F64 {
    #[cfg(feature = "planner-audit-composite")]
    const ORDER: [usize; 4] = [0, 2, 1, 3];

    #[cfg(feature = "planner-audit-composite")]
    #[inline(always)]
    fn split_lanes(x: &[Complex<f64>; 4]) -> (__m256d, __m256d) {
        // SAFETY: AVX is enabled. The two loads cover four repr(C) pairs.
        unsafe {
            let p = x.as_ptr().cast();
            let (a, b) = (_mm256_loadu_pd(p), _mm256_loadu_pd(p.add(4)));
            (_mm256_unpacklo_pd(a, b), _mm256_unpackhi_pd(a, b))
        }
    }

    #[cfg(feature = "planner-audit-composite")]
    #[inline(always)]
    fn join_lanes(re: __m256d, im: __m256d, out: &mut [Complex<f64>; 4]) {
        // SAFETY: AVX is enabled. The two stores fill four output pairs.
        unsafe {
            let p = out.as_mut_ptr().cast();
            _mm256_storeu_pd(p, _mm256_unpacklo_pd(re, im));
            _mm256_storeu_pd(p.add(4), _mm256_unpackhi_pd(re, im));
        }
    }

    #[cfg(feature = "planner-audit-composite")]
    #[inline(always)]
    fn transpose_from(rows: [&__m256d; 4]) -> [__m256d; 4] {
        // Pair 128-bit halves while loading, which needs no shuffle port.
        // SAFETY: AVX is enabled. Each load reads one half of a vector.
        unsafe {
            let half = |i: usize, h: usize| {
                let load = |v: &__m256d| _mm_loadu_pd(core::ptr::from_ref(v).cast::<f64>().add(h));
                _mm256_insertf128_pd::<1>(_mm256_castpd128_pd256(load(rows[i])), load(rows[i + 2]))
            };
            let (a, b, c, d) = (half(0, 0), half(1, 0), half(0, 2), half(1, 2));
            [
                _mm256_unpacklo_pd(a, b),
                _mm256_unpackhi_pd(a, b),
                _mm256_unpacklo_pd(c, d),
                _mm256_unpackhi_pd(c, d),
            ]
        }
    }

    #[cfg(feature = "planner-audit-power-packed")]
    #[inline(always)]
    fn packed_product(x: [Complex<f64>; 4], roots: [Complex<f64>; 4]) -> [Complex<f64>; 4] {
        // SAFETY: AVX is enabled. Each 256-bit half holds two repr(C)
        // pairs. USE_FMA guards the alternating fused operation.
        unsafe {
            let a: [__m256d; 2] = core::mem::transmute(x);
            let b: [__m256d; 2] = core::mem::transmute(roots);
            let y = core::array::from_fn(|i| {
                let re = _mm256_movedup_pd(b[i]);
                let im = _mm256_permute_pd::<0xf>(b[i]);
                let cross = _mm256_mul_pd(_mm256_permute_pd::<0x5>(a[i]), im);
                if crate::simd::USE_FMA {
                    _mm256_fmaddsub_pd(a[i], re, cross)
                } else {
                    _mm256_addsub_pd(_mm256_mul_pd(a[i], re), cross)
                }
            });
            core::mem::transmute::<[__m256d; 2], [Complex<f64>; 4]>(y)
        }
    }

    #[inline(always)]
    fn split(x: &[Complex<f64>; 4]) -> (__m256d, __m256d) {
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
    fn join(re: __m256d, im: __m256d, out: &mut [Complex<f64>; 4]) {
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
