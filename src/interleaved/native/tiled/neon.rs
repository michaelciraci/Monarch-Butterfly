use super::{Complex, Tile};
use core::arch::aarch64::*;

impl Tile<f32, 4> for crate::simd_backend::F32 {
    #[inline(always)]
    fn split(x: &[Complex<f32>; 4]) -> (float32x4_t, float32x4_t) {
        // SAFETY: Four repr(C) complex pairs contain eight adjacent f32s.
        unsafe {
            let v = vld2q_f32(x.as_ptr().cast());
            (v.0, v.1)
        }
    }
    #[inline(always)]
    fn join(re: float32x4_t, im: float32x4_t, out: &mut [Complex<f32>; 4]) {
        // SAFETY: The four output pairs provide eight writable f32s.
        unsafe { vst2q_f32(out.as_mut_ptr().cast(), float32x4x2_t(re, im)) }
    }
    #[inline(always)]
    fn transpose([a, b, c, d]: [float32x4_t; 4]) -> [float32x4_t; 4] {
        // SAFETY: The AArch64 backend uses NEON throughout.
        unsafe {
            let ab = vtrnq_f32(a, b);
            let cd = vtrnq_f32(c, d);
            [
                vcombine_f32(vget_low_f32(ab.0), vget_low_f32(cd.0)),
                vcombine_f32(vget_low_f32(ab.1), vget_low_f32(cd.1)),
                vcombine_f32(vget_high_f32(ab.0), vget_high_f32(cd.0)),
                vcombine_f32(vget_high_f32(ab.1), vget_high_f32(cd.1)),
            ]
        }
    }
}

impl Tile<f64, 2> for crate::simd_backend::F64 {
    #[inline(always)]
    fn split(x: &[Complex<f64>; 2]) -> (float64x2_t, float64x2_t) {
        // SAFETY: Two repr(C) complex pairs contain four adjacent f64s.
        unsafe {
            let v = vld2q_f64(x.as_ptr().cast());
            (v.0, v.1)
        }
    }
    #[inline(always)]
    fn join(re: float64x2_t, im: float64x2_t, out: &mut [Complex<f64>; 2]) {
        // SAFETY: The two output pairs provide four writable f64s.
        unsafe { vst2q_f64(out.as_mut_ptr().cast(), float64x2x2_t(re, im)) }
    }
    #[inline(always)]
    fn transpose([a, b]: [float64x2_t; 2]) -> [float64x2_t; 2] {
        // SAFETY: The AArch64 backend uses NEON throughout.
        unsafe { [vzip1q_f64(a, b), vzip2q_f64(a, b)] }
    }
}
