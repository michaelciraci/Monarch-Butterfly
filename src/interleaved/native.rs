//! Each lane is an independent column. Keep real and imaginary components
//! in separate native registers through the butterfly and twiddle product.
use super::{
    mixed::{butterfly, MixedValue},
    ButterflyValue, FftRoots, SimdBackend,
};
use super::{Complex, FftScalar};

#[cfg(feature = "simd-audit-native-split")]
pub(super) mod overlap;
#[cfg(all(
    feature = "simd-audit-scheduled",
    any(target_arch = "aarch64", target_arch = "x86_64")
))]
pub(crate) mod tiled;

type Vector<T> = <<T as FftScalar>::Simd as SimdBackend<T>>::Vector;

#[derive(Clone, Copy)]
struct Pack<T: FftScalar> {
    re: Vector<T>,
    im: Vector<T>,
}

impl<T: FftScalar> ButterflyValue for Pack<T> {
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self {
            re: T::Simd::add(self.re, rhs.re),
            im: T::Simd::add(self.im, rhs.im),
        }
    }
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self {
            re: T::Simd::sub(self.re, rhs.re),
            im: T::Simd::sub(self.im, rhs.im),
        }
    }
    #[inline(always)]
    fn turn<const INVERSE: bool>(self) -> Self {
        let neg = |v| T::Simd::sub(T::Simd::splat(-T::zero()), v);
        if INVERSE {
            Self {
                re: neg(self.im),
                im: self.re,
            }
        } else {
            Self {
                re: self.im,
                im: neg(self.re),
            }
        }
    }
    #[inline(always)]
    fn scale(self) -> Self {
        self.scaled(T::FRAC_1_SQRT_2())
    }
}

impl<T: FftScalar> MixedValue for Pack<T> {
    type Scalar = T;

    #[inline(always)]
    fn scaled(self, factor: T) -> Self {
        let f = T::Simd::splat(factor);
        Self {
            re: T::Simd::mul(self.re, f),
            im: T::Simd::mul(self.im, f),
        }
    }

    #[inline(always)]
    fn mul_add(self, factor: T, acc: Self) -> Self {
        let f = T::Simd::splat(factor);
        Self {
            re: T::Simd::mul_add(self.re, f, acc.re),
            im: T::Simd::mul_add(self.im, f, acc.im),
        }
    }

    #[inline(always)]
    fn mul_root(self, root: Complex<T>) -> Self {
        let re = T::Simd::splat(root.re);
        Self {
            re: T::Simd::mul_add(self.re, re, T::Simd::mul(self.im, T::Simd::splat(-root.im))),
            im: T::Simd::mul_add(self.im, re, T::Simd::mul(self.re, T::Simd::splat(root.im))),
        }
    }
}
