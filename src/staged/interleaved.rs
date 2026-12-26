//! One pass column per sample of a register.
use super::lanes::StageVector;
use crate::simd::interleaved::{self, Interleaved};
use crate::{Complex, FftScalar, Vector};

impl<T: FftScalar, const W: usize> StageVector<T, W> for Interleaved<T, true> {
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
        Self(interleaved::load::<T, W>(x))
    }
    #[inline(always)]
    fn store(self, out: &mut [Complex<T>; W]) {
        interleaved::store::<T, W, true>(self, out);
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
        // The table already has the signs of the inverse.
        let crossed = self.0.swap_parts() * im;
        Self(if INV {
            self.0.mul_add(re, crossed)
        } else {
            self.0.mul_add(re, T::Simd::splat(-T::zero()) - crossed)
        })
    }
}
