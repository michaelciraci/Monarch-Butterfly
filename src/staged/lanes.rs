//! W samples in registers and in memory.
use crate::roots::spread;
use crate::simd::interleaved::{self, Interleaved};
use crate::simd::{ComplexVector, Split, lane_order, load_samples, store_samples};
use crate::{Complex, FftScalar, Vector};

/// Whether both parts of a sample share a register, for samples of `bytes`. Faster
/// on AVX, in f64 only while the transform fits in the L1 cache.
pub(super) const fn keeps_interleaved(n: usize, bytes: usize) -> bool {
    cfg!(all(target_arch = "x86_64", target_feature = "avx")) && (bytes == 8 || n < 1024)
}

pub(super) trait StageVector<T: FftScalar, const W: usize>:
    ComplexVector<Scalar = T> + 'static
{
    /// Real and imaginary parts are in separate registers, and stay apart in memory
    /// between passes that divide into full vectors.
    const SPLIT: bool;
    /// Rows of a `Rotation` in the tables.
    const ROWS: usize = if Self::SPLIT { 1 } else { 2 };
    /// The sample in each lane after `load`.
    const ORDER: [usize; W];

    fn zero() -> Self;
    fn load(x: &[Complex<T>; W]) -> Self;
    fn store(self, out: &mut [Complex<T>; W]);
    #[inline(always)]
    fn load_split(x: &[Complex<T>; W]) -> Self {
        Self::load(x)
    }
    #[inline(always)]
    fn store_split(self, out: &mut [Complex<T>; W]) {
        self.store(out);
    }
    /// Lane j of row i becomes lane i of row j.
    fn transpose(rows: [&Self; W]) -> [Self; W];
    /// Multiply by W roots from `arrange`, or by their conjugates unless INVERSE is set.
    ///
    /// # Safety
    /// `roots` must point to `ROWS` rows.
    unsafe fn rotate<const INVERSE: bool>(self, roots: *const [Complex<T>; W]) -> Self;
}

/// Roots for W samples. Split values use one row, of W cosines and then W sines.
/// Interleaved values use the rows of `spread`.
pub(super) type Rotation<T, const W: usize> = [[Complex<T>; W]; 2];

pub(super) const fn arrange<T: FftScalar, const W: usize>(
    roots: &[Complex<T>; W],
    split: bool,
) -> Rotation<T, W> {
    let mut out = [*roots; 2];
    let mut i = 0;
    while i < W {
        let w = roots[i];
        if split {
            if i % 2 == 0 {
                out[0][i / 2].re = w.re;
            } else {
                out[0][i / 2].im = w.re;
            }
            if (W + i).is_multiple_of(2) {
                out[0][(W + i) / 2].re = w.im;
            } else {
                out[0][(W + i) / 2].im = w.im;
            }
        } else {
            [out[0][i], out[1][i]] = spread(w);
        }
        i += 1;
    }
    out
}

impl<T: FftScalar, S: Vector<T> + 'static, const W: usize> StageVector<T, W> for Split<T, S> {
    const SPLIT: bool = true;
    const ORDER: [usize; W] = {
        let mut order = [0; W];
        let mut i = 0;
        while i < W {
            order[i] = lane_order(i, W, S::HALF);
            i += 1;
        }
        order
    };

    #[inline(always)]
    fn zero() -> Self {
        let zero = S::splat(T::zero());
        Split::new(zero, zero)
    }
    #[inline(always)]
    fn load(x: &[Complex<T>; W]) -> Self {
        let [re, im] = S::split_lanes(load_samples(x));
        Split::new(re, im)
    }
    #[inline(always)]
    fn store(self, out: &mut [Complex<T>; W]) {
        store_samples(S::join_lanes([self.re, self.im]), out);
    }
    #[inline(always)]
    fn load_split(x: &[Complex<T>; W]) -> Self {
        let [re, im] = load_samples(x);
        Split::new(re, im)
    }
    #[inline(always)]
    fn store_split(self, out: &mut [Complex<T>; W]) {
        store_samples([self.re, self.im], out);
    }
    #[inline(always)]
    fn transpose(rows: [&Self; W]) -> [Self; W] {
        let re = S::transpose(rows.map(|v| v.re));
        let im = S::transpose(rows.map(|v| v.im));
        core::array::from_fn(|i| Split::new(re[i], im[i]))
    }
    #[inline(always)]
    unsafe fn rotate<const INVERSE: bool>(self, roots: *const [Complex<T>; W]) -> Self {
        // SAFETY: The caller provides one row.
        let Split { re: c, im: s, .. } = Self::load_split(unsafe { &*roots });
        let (re, im) = (self.re * c, self.im * c);
        if INVERSE {
            Split::new(self.im.neg_mul_add(s, re), self.re.mul_add(s, im))
        } else {
            Split::new(self.im.mul_add(s, re), self.re.neg_mul_add(s, im))
        }
    }
}

/// One pass column per sample of a register.
impl<T: FftScalar, const W: usize> StageVector<T, W> for Interleaved<T> {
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
        Self::new(T::Simd::splat(T::zero()))
    }
    #[inline(always)]
    fn load(x: &[Complex<T>; W]) -> Self {
        Self::new(interleaved::load::<T, T::Simd, W>(x))
    }
    #[inline(always)]
    fn store(self, out: &mut [Complex<T>; W]) {
        interleaved::store::<T, T::Simd, W>(self, out);
    }
    #[inline(always)]
    fn transpose(rows: [&Self; W]) -> [Self; W] {
        T::Simd::transpose_samples(rows.map(|v| v.0)).map(Self::new)
    }
    #[inline(always)]
    unsafe fn rotate<const INVERSE: bool>(self, roots: *const [Complex<T>; W]) -> Self {
        // SAFETY: The caller provides two rows.
        let [re, im] = unsafe { &*roots.cast::<[[Complex<T>; W]; 2]>() };
        let (re, im) = (Self::load(re).0, Self::load(im).0);
        // The table already has the signs of the inverse.
        let crossed = self.0.swap_parts() * im;
        Self::new(if INVERSE {
            self.0.mul_add(re, crossed)
        } else {
            self.0.mul_add(re, T::Simd::splat(-T::zero()) - crossed)
        })
    }
}
