//! W samples in registers and in memory.
use crate::roots::spread;
use crate::simd::interleaved::{self, Interleaved};
use crate::simd::{ComplexVector, Split, lane_order, load_samples, parts_mut, store_samples};
use crate::{Complex, FftScalar, Vector};

/// Whether both parts of a sample share a register, for samples of `bytes`. Faster
/// on AVX, in f64 only while the transform fits in the L1 cache.
pub(super) const fn keeps_interleaved(n: usize, bytes: usize) -> bool {
    crate::simd::X86 && cfg!(target_feature = "avx") && (bytes == 8 || n < 1024)
}

/// Public only because `Statics` names it.
pub trait StageVector<T: FftScalar, const W: usize>: ComplexVector<Scalar = T> + 'static {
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
    fn transpose(rows: [&Self; W]) -> [Self; W];
    /// Multiply by the first `ROWS` rows, from `arrange`. Conjugates them unless INVERSE.
    fn rotate<const INVERSE: bool>(self, roots: &[[Complex<T>; W]]) -> Self;
}

/// Roots for W samples. Split values use one row, of W cosines and then W sines.
/// Interleaved values use the rows of `spread`.
pub(super) type Rotation<T, const W: usize> = [[Complex<T>; W]; 2];

pub(super) const fn arrange_for<T: FftScalar, V: StageVector<T, W>, const W: usize>(
    roots: &[Complex<T>; W],
) -> Rotation<T, W> {
    if V::SPLIT {
        arrange::<T, W, true>(roots)
    } else {
        arrange::<T, W, false>(roots)
    }
}

const fn arrange<T: FftScalar, const W: usize, const SPLIT: bool>(
    roots: &[Complex<T>; W],
) -> Rotation<T, W> {
    let mut out = [*roots; 2];
    let mut i = 0;
    while i < W {
        let w = roots[i];
        if SPLIT {
            let row = parts_mut(&mut out[0]);
            row[i] = w.re;
            row[W + i] = w.im;
        } else {
            [out[0][i], out[1][i]] = spread(w);
        }
        i += 1;
    }
    out
}

impl<T: FftScalar, S: Vector<T> + 'static, const W: usize> StageVector<T, W> for Split<T, S> {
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
    fn rotate<const INVERSE: bool>(self, roots: &[[Complex<T>; W]]) -> Self {
        let Split { re: c, im: s, .. } = Self::load_split(&roots[0]);
        self.rotated::<INVERSE>(c, s)
    }
}

impl<T: FftScalar, const W: usize> StageVector<T, W> for Interleaved<T> {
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
    fn rotate<const INVERSE: bool>(self, roots: &[[Complex<T>; W]]) -> Self {
        let [re, im] = roots.first_chunk::<2>().unwrap();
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
