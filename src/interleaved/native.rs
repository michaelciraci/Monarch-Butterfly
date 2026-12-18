//! Each lane is an independent column. Keep real and imaginary components
//! in separate native registers through the butterfly and twiddle product.
use super::{
    mixed::{butterfly, MixedValue},
    ButterflyValue, FftRoots, SimdBackend,
};
use super::{Complex, FftScalar};

#[cfg(feature = "simd-audit-native-split")]
pub(super) mod overlap;
#[cfg(any(
    target_arch = "aarch64",
    all(feature = "simd-audit-scheduled", target_arch = "x86_64")
))]
pub(crate) mod tiled;

struct Pack<T: FftScalar, B: SimdBackend<T> = <T as FftScalar>::Simd> {
    re: B::Vector,
    im: B::Vector,
}

// Only the vector values are copied. The backend is a type-level choice.
impl<T: FftScalar, B: SimdBackend<T>> Copy for Pack<T, B> {}
impl<T: FftScalar, B: SimdBackend<T>> Clone for Pack<T, B> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T: FftScalar, B: SimdBackend<T>> ButterflyValue for Pack<T, B> {
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self {
            re: B::add(self.re, rhs.re),
            im: B::add(self.im, rhs.im),
        }
    }
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self {
            re: B::sub(self.re, rhs.re),
            im: B::sub(self.im, rhs.im),
        }
    }
    #[inline(always)]
    fn turn<const INVERSE: bool>(self) -> Self {
        let neg = |v| B::sub(B::splat(-T::zero()), v);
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

impl<T: FftScalar, B: SimdBackend<T>> MixedValue for Pack<T, B> {
    type Scalar = T;

    #[inline(always)]
    fn scaled(self, factor: T) -> Self {
        let f = B::splat(factor);
        Self {
            re: B::mul(self.re, f),
            im: B::mul(self.im, f),
        }
    }

    #[inline(always)]
    fn mul_add(self, factor: T, acc: Self) -> Self {
        let f = B::splat(factor);
        Self {
            re: B::mul_add(self.re, f, acc.re),
            im: B::mul_add(self.im, f, acc.im),
        }
    }

    #[inline(always)]
    fn mul_root(self, root: Complex<T>) -> Self {
        let re = B::splat(root.re);
        Self {
            re: B::mul_add(self.re, re, B::mul(self.im, B::splat(-root.im))),
            im: B::mul_add(self.im, re, B::mul(self.re, B::splat(root.im))),
        }
    }
}
