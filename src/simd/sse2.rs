use super::SimdBackend;
use core::arch::x86_64::*;

pub struct F32;
pub struct F64;

impl SimdBackend<f32> for F32 {
    type Vector = __m128;
    const LANES: usize = 4;

    #[inline(always)]
    unsafe fn load(ptr: *const f32) -> Self::Vector {
        // SAFETY: SSE2 is guaranteed on x86_64 and the caller provides four lanes.
        unsafe { _mm_loadu_ps(ptr) }
    }

    #[inline(always)]
    unsafe fn store(ptr: *mut f32, value: Self::Vector) {
        // SAFETY: The caller guarantees four writable contiguous lanes.
        unsafe { _mm_storeu_ps(ptr, value) };
    }

    #[inline(always)]
    fn splat(value: f32) -> Self::Vector {
        // SAFETY: SSE and SSE2 are guaranteed on x86_64.
        unsafe { _mm_set1_ps(value) }
    }
    #[inline(always)]
    fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        // SAFETY: SSE and SSE2 are guaranteed on x86_64.
        unsafe { _mm_add_ps(a, b) }
    }
    #[inline(always)]
    fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        // SAFETY: SSE and SSE2 are guaranteed on x86_64.
        unsafe { _mm_sub_ps(a, b) }
    }
    #[inline(always)]
    fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        // SAFETY: SSE and SSE2 are guaranteed on x86_64.
        unsafe { _mm_mul_ps(a, b) }
    }
    #[inline(always)]
    fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
        // SAFETY: USE_FMA requires target FMA support. The backend
        // selection guarantees the other vector operations.
        unsafe {
            if super::USE_FMA {
                _mm_fmadd_ps(a, b, c)
            } else {
                _mm_add_ps(_mm_mul_ps(a, b), c)
            }
        }
    }
    #[inline(always)]
    fn reverse_lanes(value: Self::Vector) -> Self::Vector {
        // SAFETY: SSE and SSE2 are guaranteed on x86_64.
        unsafe { _mm_shuffle_ps(value, value, 0b0001_1011) }
    }
}

impl SimdBackend<f64> for F64 {
    type Vector = __m128d;
    const LANES: usize = 2;

    #[inline(always)]
    unsafe fn load(ptr: *const f64) -> Self::Vector {
        // SAFETY: SSE2 is guaranteed on x86_64 and the caller provides two lanes.
        unsafe { _mm_loadu_pd(ptr) }
    }

    #[inline(always)]
    unsafe fn store(ptr: *mut f64, value: Self::Vector) {
        // SAFETY: The caller guarantees two writable contiguous lanes.
        unsafe { _mm_storeu_pd(ptr, value) };
    }

    #[inline(always)]
    fn splat(value: f64) -> Self::Vector {
        // SAFETY: SSE and SSE2 are guaranteed on x86_64.
        unsafe { _mm_set1_pd(value) }
    }
    #[inline(always)]
    fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        // SAFETY: SSE and SSE2 are guaranteed on x86_64.
        unsafe { _mm_add_pd(a, b) }
    }
    #[inline(always)]
    fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        // SAFETY: SSE and SSE2 are guaranteed on x86_64.
        unsafe { _mm_sub_pd(a, b) }
    }
    #[inline(always)]
    fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        // SAFETY: SSE and SSE2 are guaranteed on x86_64.
        unsafe { _mm_mul_pd(a, b) }
    }
    #[inline(always)]
    fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
        // SAFETY: USE_FMA requires target FMA support. The backend
        // selection guarantees the other vector operations.
        unsafe {
            if super::USE_FMA {
                _mm_fmadd_pd(a, b, c)
            } else {
                _mm_add_pd(_mm_mul_pd(a, b), c)
            }
        }
    }
    #[inline(always)]
    fn reverse_lanes(value: Self::Vector) -> Self::Vector {
        // SAFETY: SSE and SSE2 are guaranteed on x86_64.
        unsafe { _mm_shuffle_pd(value, value, 0b01) }
    }
}
