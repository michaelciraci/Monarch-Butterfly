//! How the staged engine holds W samples in registers and in memory.
use super::interleaved::Interleaved;
use super::radix::Kernel;
use crate::simd::{lane_order, load_samples, store_samples, Pack};
use crate::{Complex, FftScalar, SimdBackend};

/// Whether the staged engine keeps both parts of a sample in one register.
/// `bytes` is the size of a sample. On AVX this was faster for f32, where a
/// split pair of vectors needs eight columns. f64 lost to the extra shuffles.
pub(super) const fn keeps_interleaved(bytes: usize) -> bool {
    cfg!(all(target_arch = "x86_64", target_feature = "avx")) && bytes == 8
}

/// The value type that `keeps_interleaved` selects.
pub(super) trait Layout<T> {
    type Value;
}
pub(super) struct Select<const INTERLEAVED: bool>;
impl<T: FftScalar> Layout<T> for Select<false> {
    type Value = Pack<T, T::Simd>;
}
impl<T: FftScalar> Layout<T> for Select<true> {
    type Value = Interleaved<T>;
}

/// W complex samples in the registers of one backend, ready for a butterfly.
pub(super) trait Lanes<T: FftScalar, const W: usize>: Kernel<Scalar = T> {
    /// Real and imaginary parts are in separate registers. Between passes that
    /// divide into full vectors, W samples are then stored as W real values and
    /// W imaginary values.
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
    /// Multiply by W roots in the layout of `arrange`, or by their conjugates
    /// unless INV is set.
    /// # Safety
    /// `roots` must point to `ROWS` rows.
    unsafe fn rotate<const INV: bool>(self, roots: *const [Complex<T>; W]) -> Self;
}

/// Roots for W samples, ready to multiply without a shuffle. Split values use
/// the first row, as W cosines and then W sines. Interleaved values repeat
/// each cosine in the first row and each sine in the second.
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
            // Scalar i of the row is a cosine, and scalar W + i a sine.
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
            out[0][i] = Complex { re: w.re, im: w.re };
            out[1][i] = Complex { re: w.im, im: w.im };
        }
        i += 1;
    }
    out
}

impl<T: FftScalar, S: SimdBackend<T>, const W: usize> Lanes<T, W> for Pack<T, S>
where
    Self: Kernel<Scalar = T>,
{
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
        Pack::new(zero, zero)
    }
    #[inline(always)]
    fn load(x: &[Complex<T>; W]) -> Self {
        let [re, im] = S::split_lanes(load_samples(x));
        Pack::new(re, im)
    }
    #[inline(always)]
    fn store(self, out: &mut [Complex<T>; W]) {
        store_samples(S::join_lanes([self.re, self.im]), out);
    }
    #[inline(always)]
    fn load_split(x: &[Complex<T>; W]) -> Self {
        let [re, im] = load_samples(x);
        Pack::new(re, im)
    }
    #[inline(always)]
    fn store_split(self, out: &mut [Complex<T>; W]) {
        store_samples([self.re, self.im], out);
    }
    #[inline(always)]
    fn transpose(rows: [&Self; W]) -> [Self; W] {
        let re = S::transpose(rows.map(|v| v.re));
        let im = S::transpose(rows.map(|v| v.im));
        core::array::from_fn(|i| Pack::new(re[i], im[i]))
    }
    #[inline(always)]
    unsafe fn rotate<const INV: bool>(self, roots: *const [Complex<T>; W]) -> Self {
        // SAFETY: The caller provides one row.
        let Pack { re: c, im: s, .. } = Self::load_split(unsafe { &*roots });
        let neg = S::splat(-T::zero()) - s;
        let (minus, plus) = if INV { (neg, s) } else { (s, neg) };
        Pack::new(
            S::mul_add(self.re, c, self.im * minus),
            S::mul_add(self.im, c, self.re * plus),
        )
    }
}
