//! One pass column per sample of a register.
use super::lanes::Lanes;
use crate::simd::Interleaved;
use crate::{Complex, FftScalar, SimdBackend};

impl<T: FftScalar, const W: usize> Lanes<T, W> for Interleaved<T, true> {
    const SPLIT: bool = false;
    const ORDER: [usize; W] = {
        let mut order = [0; W];
        let mut i = 0;
        while i < W {
            order[i] = i;
            i += 1;
        }
        order
    };
    #[inline(always)]
    fn zero() -> Self {
        Self(T::Simd::splat(T::zero()))
    }
    #[inline(always)]
    fn load(x: &[Complex<T>; W]) -> Self {
        const { assert!(T::Simd::LANES == 2 * W) }
        // SAFETY: The array of repr(C) pairs fills one vector.
        Self(unsafe { T::Simd::load(x.as_ptr().cast()) })
    }
    #[inline(always)]
    fn store(self, out: &mut [Complex<T>; W]) {
        const { assert!(T::Simd::LANES == 2 * W) }
        // SAFETY: One vector fills the array of repr(C) pairs.
        unsafe { T::Simd::store(out.as_mut_ptr().cast(), self.0) }
    }
    #[inline(always)]
    fn transpose(rows: [&Self; W]) -> [Self; W] {
        T::Simd::transpose_samples(rows.map(|v| v.0)).map(Self)
    }
    #[inline(always)]
    unsafe fn rotate<const INV: bool>(self, roots: *const [Complex<T>; W]) -> Self {
        // SAFETY: The caller provides two rows.
        let [re, im] = unsafe { &*roots.cast::<[[Complex<T>; W]; 2]>() };
        let (re, im) = (Self::load(re).0, Self::load(im).0);
        // The table alternates the signs of the sines, so the direction only
        // decides between adding and subtracting.
        let crossed = self.0.swap_parts() * im;
        Self(if INV {
            self.0.mul_add(re, crossed)
        } else {
            self.0.mul_add(re, T::Simd::splat(-T::zero()) - crossed)
        })
    }
}
