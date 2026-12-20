use super::SimdBackend;
use core::arch::aarch64::*;

pub struct F32;
pub struct F64;

impl SimdBackend<f32> for F32 {
    type Vector = float32x4_t;
    const LANES: usize = 4;

    #[inline(always)]
    unsafe fn load(ptr: *const f32) -> Self::Vector {
        // SAFETY: The caller guarantees four initialized contiguous lanes.
        unsafe { vld1q_f32(ptr) }
    }

    #[inline(always)]
    unsafe fn store(ptr: *mut f32, value: Self::Vector) {
        // SAFETY: The caller guarantees four writable contiguous lanes.
        unsafe { vst1q_f32(ptr, value) };
    }

    #[inline(always)]
    fn splat(value: f32) -> Self::Vector {
        unsafe { vdupq_n_f32(value) }
    }
    #[inline(always)]
    fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        unsafe { vaddq_f32(a, b) }
    }
    #[inline(always)]
    fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        unsafe { vsubq_f32(a, b) }
    }
    #[inline(always)]
    fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        unsafe { vmulq_f32(a, b) }
    }
    #[inline(always)]
    fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
        unsafe { vfmaq_f32(c, a, b) }
    }
    #[inline(always)]
    fn reverse_lanes(value: Self::Vector) -> Self::Vector {
        unsafe {
            let reversed_pairs = vrev64q_f32(value);
            vextq_f32(reversed_pairs, reversed_pairs, 2)
        }
    }
}

impl SimdBackend<f64> for F64 {
    type Vector = float64x2_t;
    const LANES: usize = 2;

    #[inline(always)]
    unsafe fn load(ptr: *const f64) -> Self::Vector {
        // SAFETY: The caller guarantees two initialized contiguous lanes.
        unsafe { vld1q_f64(ptr) }
    }

    #[inline(always)]
    unsafe fn store(ptr: *mut f64, value: Self::Vector) {
        // SAFETY: The caller guarantees two writable contiguous lanes.
        unsafe { vst1q_f64(ptr, value) };
    }

    #[inline(always)]
    fn splat(value: f64) -> Self::Vector {
        unsafe { vdupq_n_f64(value) }
    }
    #[inline(always)]
    fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        unsafe { vaddq_f64(a, b) }
    }
    #[inline(always)]
    fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        unsafe { vsubq_f64(a, b) }
    }
    #[inline(always)]
    fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        unsafe { vmulq_f64(a, b) }
    }
    #[inline(always)]
    fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
        unsafe { vfmaq_f64(c, a, b) }
    }
    #[inline(always)]
    fn reverse_lanes(value: Self::Vector) -> Self::Vector {
        unsafe { vextq_f64(value, value, 1) }
    }
}
