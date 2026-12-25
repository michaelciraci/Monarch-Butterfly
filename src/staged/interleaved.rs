//! Complex samples next to their imaginary parts, as they are in memory. One
//! register holds half as many samples as it has lanes.
use super::lanes::Lanes;
use super::radix::Kernel;
use crate::simd::ComplexVector;
use crate::{Complex, FftScalar, SimdBackend};
use core::ops::{Add, Sub};

pub(super) struct Interleaved<T: FftScalar>(T::Simd);

impl<T: FftScalar> Copy for Interleaved<T> {}
impl<T: FftScalar> Clone for Interleaved<T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T: FftScalar> Interleaved<T> {
    /// Multiply by roots, or their conjugates, whose parts are repeated across
    /// each pair of lanes. LLVM fuses this into one alternating instruction
    /// where there is one.
    #[inline(always)]
    fn product<const CONJUGATE: bool>(self, re: T::Simd, im: T::Simd) -> Self {
        let crossed = self.0.swap_parts() * im;
        let plus = self.0.mul_add(re, crossed);
        let minus = self.0.mul_add(re, T::Simd::splat(-T::zero()) - crossed);
        let (even, odd) = if CONJUGATE {
            (plus, minus)
        } else {
            (minus, plus)
        };
        Self(even.pick(
            odd,
            #[inline(always)]
            |i| i + i % 2 * T::Simd::LANES,
        ))
    }
}

impl<T: FftScalar> Add for Interleaved<T> {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self(self.0 + rhs.0)
    }
}
impl<T: FftScalar> Sub for Interleaved<T> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self(self.0 - rhs.0)
    }
}

impl<T: FftScalar> ComplexVector for Interleaved<T> {
    type Scalar = T;
    #[inline(always)]
    fn turn<const INVERSE: bool>(self) -> Self {
        Self(self.0.swap_parts().negate_alternate::<INVERSE>())
    }
    #[inline(always)]
    fn scaled(self, factor: T) -> Self {
        Self(self.0 * T::Simd::splat(factor))
    }
    #[inline(always)]
    fn mul_add(self, factor: T, acc: Self) -> Self {
        Self(self.0.mul_add(T::Simd::splat(factor), acc.0))
    }
    #[inline(always)]
    fn mul_root(self, root: Complex<T>) -> Self {
        self.product::<false>(T::Simd::splat(root.re), T::Simd::splat(root.im))
    }
}

impl<T: FftScalar, const W: usize> Lanes<T, W> for Interleaved<T>
where
    Self: Kernel<Scalar = T>,
{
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
        if INV {
            self.product::<false>(re, im)
        } else {
            self.product::<true>(re, im)
        }
    }
}
