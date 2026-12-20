use super::SimdBackend;
use core::arch::x86_64::*;

pub struct F32;
pub struct F64;

impl SimdBackend<f32> for F32 {
    type Vector = __m256;
    const LANES: usize = 8;

    #[inline(always)]
    fn narrow() -> core::marker::PhantomData<impl SimdBackend<f32>> {
        core::marker::PhantomData::<super::sse2::F32>
    }

    #[inline(always)]
    unsafe fn load(ptr: *const f32) -> Self::Vector {
        // SAFETY: AVX is enabled for this binary; the caller supplies eight lanes.
        unsafe { _mm256_loadu_ps(ptr) }
    }

    #[inline(always)]
    fn rotate4<const INVERSE: bool>(
        row: [num_complex::Complex<f32>; 4],
    ) -> [num_complex::Complex<f32>; 4] {
        // SAFETY: AVX is enabled. Four repr(C) pairs fill a vector.
        unsafe {
            let mask = if INVERSE { [-0.0f32, 0.0] } else { [0.0, -0.0] };
            let sign: __m256 = core::mem::transmute([mask; 4]);
            let x: __m256 = core::mem::transmute(row);
            core::mem::transmute::<_, [num_complex::Complex<f32>; 4]>(_mm256_xor_ps(
                _mm256_permute_ps::<0xb1>(x),
                sign,
            ))
        }
    }

    #[inline(always)]
    fn transpose4(
        rows: [[num_complex::Complex<f32>; 4]; 4],
    ) -> [[num_complex::Complex<f32>; 4]; 4] {
        // SAFETY: AVX is enabled for this target. Each repr(C) f32 pair
        // occupies one 64-bit lane. Only shuffle its bits, never convert.
        unsafe {
            let [a, b, c, d]: [__m256d; 4] = core::mem::transmute(rows);
            let ab_even = _mm256_unpacklo_pd(a, b);
            let ab_odd = _mm256_unpackhi_pd(a, b);
            let cd_even = _mm256_unpacklo_pd(c, d);
            let cd_odd = _mm256_unpackhi_pd(c, d);
            core::mem::transmute::<[__m256d; 4], [[num_complex::Complex<f32>; 4]; 4]>([
                _mm256_permute2f128_pd::<0x20>(ab_even, cd_even),
                _mm256_permute2f128_pd::<0x20>(ab_odd, cd_odd),
                _mm256_permute2f128_pd::<0x31>(ab_even, cd_even),
                _mm256_permute2f128_pd::<0x31>(ab_odd, cd_odd),
            ])
        }
    }

    #[inline(always)]
    unsafe fn store(ptr: *mut f32, value: Self::Vector) {
        // SAFETY: AVX is enabled and the caller supplies eight writable lanes.
        unsafe { _mm256_storeu_ps(ptr, value) }
    }
    #[inline(always)]
    fn splat(value: f32) -> Self::Vector {
        unsafe { _mm256_set1_ps(value) }
    }
    #[inline(always)]
    fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        unsafe { _mm256_add_ps(a, b) }
    }
    #[inline(always)]
    fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        unsafe { _mm256_sub_ps(a, b) }
    }
    #[inline(always)]
    fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        unsafe { _mm256_mul_ps(a, b) }
    }
    #[inline(always)]
    fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
        // SAFETY: USE_FMA requires target FMA support. The backend
        // selection guarantees the other vector operations.
        unsafe {
            if super::USE_FMA {
                _mm256_fmadd_ps(a, b, c)
            } else {
                _mm256_add_ps(_mm256_mul_ps(a, b), c)
            }
        }
    }
    #[inline(always)]
    fn reverse_lanes(value: Self::Vector) -> Self::Vector {
        unsafe {
            let reversed = _mm256_permute_ps(value, 0b0001_1011);
            _mm256_permute2f128_ps(reversed, reversed, 0x01)
        }
    }
}

impl SimdBackend<f64> for F64 {
    type Vector = __m256d;
    const LANES: usize = 4;

    #[inline(always)]
    fn narrow() -> core::marker::PhantomData<impl SimdBackend<f64>> {
        core::marker::PhantomData::<super::sse2::F64>
    }

    #[inline(always)]
    unsafe fn load(ptr: *const f64) -> Self::Vector {
        // SAFETY: AVX is enabled for this binary; the caller supplies four lanes.
        unsafe { _mm256_loadu_pd(ptr) }
    }

    #[inline(always)]
    fn rotate4<const INVERSE: bool>(
        row: [num_complex::Complex<f64>; 4],
    ) -> [num_complex::Complex<f64>; 4] {
        // SAFETY: AVX is enabled. Four repr(C) pairs fill two vectors.
        unsafe {
            let mask = if INVERSE { [-0.0f64, 0.0] } else { [0.0, -0.0] };
            let sign: __m256d = core::mem::transmute([mask; 2]);
            let x: [__m256d; 2] = core::mem::transmute(row);
            let result = x.map(|v| _mm256_xor_pd(_mm256_permute_pd::<0b0101>(v), sign));
            core::mem::transmute::<_, [num_complex::Complex<f64>; 4]>(result)
        }
    }

    #[inline(always)]
    unsafe fn store(ptr: *mut f64, value: Self::Vector) {
        // SAFETY: AVX is enabled and the caller supplies four writable lanes.
        unsafe { _mm256_storeu_pd(ptr, value) }
    }
    #[inline(always)]
    fn splat(value: f64) -> Self::Vector {
        unsafe { _mm256_set1_pd(value) }
    }
    #[inline(always)]
    fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        unsafe { _mm256_add_pd(a, b) }
    }
    #[inline(always)]
    fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        unsafe { _mm256_sub_pd(a, b) }
    }
    #[inline(always)]
    fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        unsafe { _mm256_mul_pd(a, b) }
    }
    #[inline(always)]
    fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
        // SAFETY: USE_FMA requires target FMA support. The backend
        // selection guarantees the other vector operations.
        unsafe {
            if super::USE_FMA {
                _mm256_fmadd_pd(a, b, c)
            } else {
                _mm256_add_pd(_mm256_mul_pd(a, b), c)
            }
        }
    }
    #[inline(always)]
    fn reverse_lanes(value: Self::Vector) -> Self::Vector {
        unsafe {
            let reversed = _mm256_permute_pd(value, 0b0101);
            _mm256_permute2f128_pd(reversed, reversed, 0x01)
        }
    }
}
