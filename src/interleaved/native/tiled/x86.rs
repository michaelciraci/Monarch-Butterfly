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
    const ORDER: [usize; 8] = [0, 1, 4, 5, 2, 3, 6, 7];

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

    #[inline(always)]
    fn join_lanes(re: __m256, im: __m256, out: &mut [Complex<f32>; 8]) {
        // SAFETY: AVX is enabled. The two stores fill eight output pairs.
        unsafe {
            let p = out.as_mut_ptr().cast();
            _mm256_storeu_ps(p, _mm256_unpacklo_ps(re, im));
            _mm256_storeu_ps(p.add(8), _mm256_unpackhi_ps(re, im));
        }
    }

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
    const ORDER: [usize; 4] = [0, 2, 1, 3];

    #[inline(always)]
    fn split_lanes(x: &[Complex<f64>; 4]) -> (__m256d, __m256d) {
        // SAFETY: AVX is enabled. The two loads cover four repr(C) pairs.
        unsafe {
            let p = x.as_ptr().cast();
            let (a, b) = (_mm256_loadu_pd(p), _mm256_loadu_pd(p.add(4)));
            (_mm256_unpacklo_pd(a, b), _mm256_unpackhi_pd(a, b))
        }
    }

    #[inline(always)]
    fn join_lanes(re: __m256d, im: __m256d, out: &mut [Complex<f64>; 4]) {
        // SAFETY: AVX is enabled. The two stores fill four output pairs.
        unsafe {
            let p = out.as_mut_ptr().cast();
            _mm256_storeu_pd(p, _mm256_unpacklo_pd(re, im));
            _mm256_storeu_pd(p.add(4), _mm256_unpackhi_pd(re, im));
        }
    }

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

/// Complex samples next to their imaginary parts, as they are in memory. One
/// AVX register holds four f32 samples or two f64 samples.
#[cfg(all(target_feature = "avx", not(feature = "simd-audit-sse2")))]
mod interleaved {
    use super::super::super::super::{mixed::MixedValue, ButterflyValue};
    use super::super::staged::Lanes;
    use super::super::SimdBackend;
    use super::*;
    use crate::FftScalar;

    pub(crate) struct Interleaved<T: FftScalar>(<T::Simd as SimdBackend<T>>::Vector);
    impl<T: FftScalar> Copy for Interleaved<T> {}
    impl<T: FftScalar> Clone for Interleaved<T> {
        fn clone(&self) -> Self {
            *self
        }
    }

    macro_rules! implement {
        ($t:ty, $w:literal, $swap:expr, $alternate:expr, $transpose:expr) => {
            type B = <$t as FftScalar>::Simd;
            type V = <B as SimdBackend<$t>>::Vector;

            impl Interleaved<$t> {
                // Alternating signs, starting with `even`.
                #[inline(always)]
                fn signs(even: $t, odd: $t) -> V {
                    let signs: [[$t; 2]; $w] = [[even, odd]; $w];
                    // SAFETY: The array fills one vector.
                    unsafe { B::load(signs.as_ptr().cast()) }
                }
                /// Multiply by roots whose parts are repeated across each pair.
                #[inline(always)]
                fn product<const CONJUGATE: bool>(self, re: V, im: V) -> Self {
                    let crossed = B::mul($swap(self.0), im);
                    Self($alternate(self.0, re, crossed, CONJUGATE))
                }
            }

            impl ButterflyValue for Interleaved<$t> {
                #[inline(always)]
                fn add(self, rhs: Self) -> Self {
                    Self(B::add(self.0, rhs.0))
                }
                #[inline(always)]
                fn sub(self, rhs: Self) -> Self {
                    Self(B::sub(self.0, rhs.0))
                }
                #[inline(always)]
                fn turn<const INVERSE: bool>(self) -> Self {
                    let signs = if INVERSE {
                        Self::signs(-0.0, 0.0)
                    } else {
                        Self::signs(0.0, -0.0)
                    };
                    Self(flip($swap(self.0), signs))
                }
                #[inline(always)]
                fn scale(self) -> Self {
                    self.scaled(<$t as num_traits::FloatConst>::FRAC_1_SQRT_2())
                }
            }

            impl MixedValue for Interleaved<$t> {
                type Scalar = $t;
                #[inline(always)]
                fn scaled(self, factor: $t) -> Self {
                    Self(B::mul(self.0, B::splat(factor)))
                }
                #[inline(always)]
                fn mul_add(self, factor: $t, acc: Self) -> Self {
                    Self(B::mul_add(self.0, B::splat(factor), acc.0))
                }
                #[inline(always)]
                fn mul_root(self, root: Complex<$t>) -> Self {
                    self.product::<false>(B::splat(root.re), B::splat(root.im))
                }
            }

            impl Lanes<$t, $w> for Interleaved<$t> {
                const SPLIT: bool = false;
                const ORDER: [usize; $w] = {
                    let mut order = [0; $w];
                    let mut i = 0;
                    while i < $w {
                        order[i] = i;
                        i += 1;
                    }
                    order
                };
                #[inline(always)]
                fn zero() -> Self {
                    Self(B::splat(0.0))
                }
                #[inline(always)]
                fn load(x: &[Complex<$t>; $w]) -> Self {
                    // SAFETY: The array of repr(C) pairs fills one vector.
                    Self(unsafe { B::load(x.as_ptr().cast()) })
                }
                #[inline(always)]
                fn store(self, out: &mut [Complex<$t>; $w]) {
                    // SAFETY: One vector fills the array of repr(C) pairs.
                    unsafe { B::store(out.as_mut_ptr().cast(), self.0) }
                }
                #[inline(always)]
                fn transpose(rows: [&Self; $w]) -> [Self; $w] {
                    $transpose(rows)
                }
                #[inline(always)]
                unsafe fn rotate<const INV: bool>(self, roots: *const [Complex<$t>; $w]) -> Self {
                    // SAFETY: The caller provides two rows.
                    let [re, im] = unsafe { &*roots.cast::<[[Complex<$t>; $w]; 2]>() };
                    let (re, im) = (Self::load(re).0, Self::load(im).0);
                    if INV {
                        self.product::<false>(re, im)
                    } else {
                        self.product::<true>(re, im)
                    }
                }
            }
        };
    }

    // SAFETY throughout: AVX is enabled for this module, and USE_FMA requires
    // FMA. Loads read one half of a vector that is in memory.
    mod single {
        use super::*;
        #[inline(always)]
        fn flip(a: __m256, signs: __m256) -> __m256 {
            unsafe { _mm256_xor_ps(a, signs) }
        }
        #[inline(always)]
        fn alternate(a: __m256, b: __m256, c: __m256, plus_first: bool) -> __m256 {
            unsafe {
                match (crate::simd::USE_FMA, plus_first) {
                    (true, false) => _mm256_fmaddsub_ps(a, b, c),
                    (true, true) => _mm256_fmsubadd_ps(a, b, c),
                    (false, false) => _mm256_addsub_ps(_mm256_mul_ps(a, b), c),
                    (false, true) => {
                        let c = _mm256_xor_ps(c, _mm256_set1_ps(-0.0));
                        _mm256_addsub_ps(_mm256_mul_ps(a, b), c)
                    }
                }
            }
        }
        #[inline(always)]
        fn transpose(rows: [&Interleaved<f32>; 4]) -> [Interleaved<f32>; 4] {
            unsafe {
                let half = |i: usize, h: usize| {
                    let load = |v: &Interleaved<f32>| {
                        _mm_loadu_pd(core::ptr::from_ref(v).cast::<f64>().add(h))
                    };
                    let low = _mm256_castpd128_pd256(load(rows[i]));
                    _mm256_insertf128_pd::<1>(low, load(rows[i + 2]))
                };
                let (a, b, c, d) = (half(0, 0), half(1, 0), half(0, 2), half(1, 2));
                [
                    _mm256_unpacklo_pd(a, b),
                    _mm256_unpackhi_pd(a, b),
                    _mm256_unpacklo_pd(c, d),
                    _mm256_unpackhi_pd(c, d),
                ]
                .map(|v| Interleaved(_mm256_castpd_ps(v)))
            }
        }
        implement!(
            f32,
            4,
            |v| unsafe { _mm256_permute_ps::<0xb1>(v) },
            alternate,
            transpose
        );
    }

    mod double {
        use super::*;
        #[inline(always)]
        fn flip(a: __m256d, signs: __m256d) -> __m256d {
            unsafe { _mm256_xor_pd(a, signs) }
        }
        #[inline(always)]
        fn alternate(a: __m256d, b: __m256d, c: __m256d, plus_first: bool) -> __m256d {
            unsafe {
                match (crate::simd::USE_FMA, plus_first) {
                    (true, false) => _mm256_fmaddsub_pd(a, b, c),
                    (true, true) => _mm256_fmsubadd_pd(a, b, c),
                    (false, false) => _mm256_addsub_pd(_mm256_mul_pd(a, b), c),
                    (false, true) => {
                        let c = _mm256_xor_pd(c, _mm256_set1_pd(-0.0));
                        _mm256_addsub_pd(_mm256_mul_pd(a, b), c)
                    }
                }
            }
        }
        #[inline(always)]
        fn transpose([a, b]: [&Interleaved<f64>; 2]) -> [Interleaved<f64>; 2] {
            unsafe {
                [
                    Interleaved(_mm256_permute2f128_pd::<0x20>(a.0, b.0)),
                    Interleaved(_mm256_permute2f128_pd::<0x31>(a.0, b.0)),
                ]
            }
        }
        implement!(
            f64,
            2,
            |v| unsafe { _mm256_permute_pd::<0b0101>(v) },
            alternate,
            transpose
        );
    }
}
#[cfg(all(target_feature = "avx", not(feature = "simd-audit-sse2")))]
pub(crate) use interleaved::Interleaved;
