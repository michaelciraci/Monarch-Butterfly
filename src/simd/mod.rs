//! A Vector holds scalar lanes. ComplexVector is the arithmetic used by
//! the butterflies. A complex value can occupy one or two registers.
//!
//! Interleaved    [re0 im0 re1 im1]
//! Split          [re0 re1 re2 re3] [im0 im1 im2 im3]
//!
//! split_lanes and join_lanes convert between layouts. On AVX the split
//! representation keeps the native shuffle order within each 128-bit chunk.
use crate::FftScalar;
use crate::factors::Below;
use crate::primes::Column;
use crate::scalar::Arithmetic;
use core::mem::MaybeUninit;
use core::ops::{Add, Mul, Sub};
use num_complex::Complex;

// Whether there are kernels for this target. Soft-float targets lack the features.
pub(crate) const ARM: bool = cfg!(all(target_arch = "aarch64", target_feature = "neon"));
pub(crate) const X86: bool = cfg!(all(target_arch = "x86_64", target_feature = "sse2"));
/// x86 vector FMA. AArch64 uses fused instructions independently.
pub(crate) const X86_FMA: bool = cfg!(all(target_feature = "avx", target_feature = "fma"));

/// Lanes of the widest vector, f32 on AVX.
pub(crate) const MAX_LANES: usize = if cfg!(target_feature = "avx512f") {
    16
} else {
    8
};

#[cfg(all(target_arch = "x86_64", target_feature = "avx512f"))]
pub(crate) use native::CompactF32;
#[cfg(not(all(target_arch = "x86_64", target_feature = "avx512f")))]
pub(crate) type CompactF32 = F32;

/// A vector of scalars. Public only because `Arithmetic` names it.
pub trait Vector<T: Arithmetic>:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self>
{
    const LANES: usize;
    /// Lanes in 128 bits, the unit of AVX shuffles.
    const HALF: usize = 16 / size_of::<T>();
    /// A 128-bit vector, for partial groups.
    type Narrow: Vector<T>;

    /// Read or write the first LANES scalars.
    fn load(input: &[T]) -> Self;
    fn store(output: &mut [T], value: Self);
    fn store_uninit(output: &mut [MaybeUninit<T>], value: Self);
    fn splat(value: T) -> Self;
    #[inline(always)]
    fn splat_sample(_value: &Complex<T>) -> Self {
        unreachable!("one lane cannot hold a sample")
    }
    #[inline(always)]
    fn first_sample(self) -> Complex<T> {
        unreachable!("one lane cannot hold a sample")
    }
    /// `self * b + c`, fused where the target can.
    fn mul_add(self, b: Self, c: Self) -> Self;
    /// `c - self * b`, fused where the target can.
    fn neg_mul_add(self, b: Self, c: Self) -> Self;
    /// Negates the even lanes, or the odd ones.
    fn negate_alternate<const EVEN: bool>(self) -> Self;
    /// Lane i of the result is lane `from(i)` of `self` followed by `other`.
    /// `from` must depend only on i, so that it becomes one shuffle.
    fn pick(self, other: Self, from: impl Fn(usize) -> usize) -> Self;

    /// Alternates the lanes of two vectors, within each 128-bit chunk.
    fn interleave(self, other: Self) -> (Self, Self);
    /// Pairs the low 128-bit halves of two vectors, and the high ones.
    #[inline(always)]
    fn pair_halves(self, other: Self) -> (Self, Self) {
        (self, other)
    }
    /// Lane j of row i becomes lane i of row j.
    fn transpose<const R: usize>(rows: [Self; R]) -> [Self; R];
    /// `transpose` for rows of samples, which take two lanes each.
    #[inline(always)]
    fn transpose_samples<const R: usize>(_rows: [Self; R]) -> [Self; R] {
        unreachable!("one lane cannot hold a sample")
    }

    /// Swaps the two parts of each interleaved sample.
    #[inline(always)]
    fn swap_parts(self) -> Self {
        self.pick(self, |i| i ^ 1)
    }

    /// Real and imaginary parts of `LANES` samples, in `lane_order`.
    #[inline(always)]
    fn split_lanes([a, b]: [Self; 2]) -> [Self; 2] {
        let from = |i| 2 * lane_order(i, Self::LANES, Self::HALF);
        [a.pick(b, from), a.pick(b, |i| from(i) + 1)]
    }
    /// The inverse of `split_lanes`.
    #[inline(always)]
    fn join_lanes([re, im]: [Self; 2]) -> [Self; 2] {
        let (a, b) = re.interleave(im);
        [a, b]
    }
}

/// The sample in lane i after `split_lanes`. `join_lanes` undoes it.
pub(crate) const fn lane_order(i: usize, lanes: usize, half: usize) -> usize {
    let run = half / 2;
    i / half * run + i % half / run * (lanes / 2) + i % run
}

/// `Float::mul_add` runs in software without num-traits/std.
macro_rules! fused_mul_add {
    ($x86:ident, $set:ident, $get:ident, $neon:ident, $dup:ident) => {
        #[cfg(not(any(
            all(target_arch = "x86_64", target_feature = "fma"),
            all(target_arch = "aarch64", target_feature = "neon")
        )))]
        #[inline(always)]
        fn fused_mul_add(self, b: Self, c: Self) -> Self {
            if Self::Simd::LANES == 1 {
                // LLVM can fuse these in f64.
                self.algebraic_mul(b).algebraic_add(c)
            } else {
                self * b + c
            }
        }

        #[cfg(all(target_arch = "x86_64", target_feature = "fma"))]
        #[inline(always)]
        fn fused_mul_add(self, b: Self, c: Self) -> Self {
            use core::arch::x86_64::*;
            // SAFETY: the target has FMA.
            unsafe { $get($x86($set(self), $set(b), $set(c))) }
        }

        #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
        #[inline(always)]
        fn fused_mul_add(self, b: Self, c: Self) -> Self {
            use core::arch::aarch64::*;
            // SAFETY: the target has NEON.
            unsafe { $neon::<0>(c, self, $dup(b)) }
        }
    };
}
pub(crate) use fused_mul_add;

/// Interleaved real and imaginary parts in memory order.
#[inline(always)]
pub(crate) fn parts<T: FftScalar>(x: &[Complex<T>]) -> &[T] {
    // SAFETY: Complex<T> is a repr(C) pair of T with no padding.
    unsafe { core::slice::from_raw_parts(x.as_ptr().cast(), 2 * x.len()) }
}

#[inline(always)]
pub(crate) const fn parts_mut<T: FftScalar>(x: &mut [Complex<T>]) -> &mut [T] {
    // SAFETY: Same layout as in parts, with exclusive access to the slice.
    unsafe { core::slice::from_raw_parts_mut(x.as_mut_ptr().cast(), 2 * x.len()) }
}

/// The two registers that W samples fill.
#[inline(always)]
pub(crate) fn load_samples<T: FftScalar, B: Vector<T>, const W: usize>(
    x: &[Complex<T>; W],
) -> [B; 2] {
    const { assert!(B::LANES == W) }
    let x = parts(x);
    [B::load(x), B::load(&x[W..])]
}

#[inline(always)]
pub(crate) fn store_samples<T: FftScalar, B: Vector<T>, const W: usize>(
    [a, b]: [B; 2],
    x: &mut [Complex<T>; W],
) {
    const { assert!(B::LANES == W) }
    let x = parts_mut(x);
    B::store(x, a);
    B::store(&mut x[W..], b);
}

impl<T: FftScalar, const N: usize, const LEN: usize> Column<'_, T, N, LEN> {
    /// Copies `*self.get(order[i])` to `out[i]` and initializes all of `out`.
    ///
    /// Not a plain loop on AVX2, where LLVM would use slow gather instructions.
    #[inline(always)]
    pub(crate) fn gather<const COUNT: usize>(
        self,
        order: &[Below<N>; COUNT],
        out: &mut [MaybeUninit<Complex<T>>; COUNT],
    ) {
        #[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
        {
            use core::arch::x86_64::*;
            const { assert!(COUNT.is_multiple_of(2)) }
            for (at, out) in order
                .as_chunks::<2>()
                .0
                .iter()
                .zip(out.as_chunks_mut::<2>().0)
            {
                let [a, b] = at.map(|i| core::ptr::from_ref(self.get(i)));
                // SAFETY: The size selects the scalar type. Each pointer reads or
                // writes whole samples inside checked references.
                unsafe {
                    if size_of::<Complex<T>>() == 8 {
                        // Complex<f32> is only 4-byte aligned.
                        let [a, b] = [a, b].map(|x| x.cast::<f64>().read_unaligned());
                        let pair = _mm_setr_pd(a, b);
                        _mm_storeu_pd(out.as_mut_ptr().cast(), pair);
                    } else {
                        let [x, y]: [*mut __m128d; 2] =
                            [out.as_mut_ptr().cast(), (&raw mut out[1]).cast()];
                        _mm_storeu_pd(x.cast(), _mm_loadu_pd(a.cast()));
                        _mm_storeu_pd(y.cast(), _mm_loadu_pd(b.cast()));
                    }
                }
            }
        }
        #[cfg(not(all(target_arch = "x86_64", target_feature = "avx2")))]
        for (&at, out) in order.iter().zip(out) {
            out.write(*self.get(at));
        }
    }
}

/// One lane, for targets without vectors and the shortest transforms.
#[doc(hidden)]
#[derive(Copy, Clone)]
pub struct ScalarBackend<T>(pub(crate) T);

impl<T: FftScalar> Add for ScalarBackend<T> {
    type Output = Self;
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self(self.0 + rhs.0)
    }
}
impl<T: FftScalar> Sub for ScalarBackend<T> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self(self.0 - rhs.0)
    }
}
impl<T: FftScalar> Mul for ScalarBackend<T> {
    type Output = Self;
    #[inline(always)]
    fn mul(self, rhs: Self) -> Self {
        Self(self.0 * rhs.0)
    }
}

impl<T: FftScalar> Vector<T> for ScalarBackend<T> {
    const LANES: usize = 1;
    type Narrow = Self;

    #[inline(always)]
    fn load(input: &[T]) -> Self {
        Self(input[0])
    }
    #[inline(always)]
    fn store(output: &mut [T], value: Self) {
        output[0] = value.0;
    }
    #[inline(always)]
    fn store_uninit(output: &mut [MaybeUninit<T>], value: Self) {
        output[0].write(value.0);
    }
    #[inline(always)]
    fn splat(value: T) -> Self {
        Self(value)
    }
    #[inline(always)]
    fn mul_add(self, b: Self, c: Self) -> Self {
        Self(self.0.fused_mul_add(b.0, c.0))
    }
    #[inline(always)]
    fn neg_mul_add(self, b: Self, c: Self) -> Self {
        Self((-self.0).fused_mul_add(b.0, c.0))
    }
    #[inline(always)]
    fn negate_alternate<const EVEN: bool>(self) -> Self {
        if EVEN { Self(-self.0) } else { self }
    }
    #[inline(always)]
    fn pick(self, other: Self, from: impl Fn(usize) -> usize) -> Self {
        if from(0) == 0 { self } else { other }
    }
    #[inline(always)]
    fn interleave(self, other: Self) -> (Self, Self) {
        (self, other)
    }
    #[inline(always)]
    fn transpose<const R: usize>(rows: [Self; R]) -> [Self; R] {
        rows
    }
}

mod complex;
pub(crate) use complex::{ComplexVector, Split};

pub(crate) mod interleaved;
pub(crate) use interleaved::Interleaved;

// Check the features too: x86_64-unknown-none and other soft-float targets lack them.
#[cfg(any(
    all(target_arch = "aarch64", target_feature = "neon"),
    all(target_arch = "x86_64", target_feature = "sse2")
))]
mod native;
#[cfg(not(any(
    all(target_arch = "aarch64", target_feature = "neon"),
    all(target_arch = "x86_64", target_feature = "sse2")
)))]
mod native {
    pub(crate) type F32 = super::ScalarBackend<f32>;
    pub(crate) type F64 = super::ScalarBackend<f64>;
}
pub(crate) use native::{F32, F64};

#[cfg(all(test, any(target_arch = "x86_64", target_arch = "aarch64")))]
mod tests {
    use super::{F32, F64, FftScalar, Vector, X86_FMA};
    use core::array::from_fn;

    const FUSED: bool = X86_FMA || cfg!(target_arch = "aarch64");

    fn lanes<T: FftScalar, V: Vector<T>, const N: usize>(value: V) -> [T; N] {
        assert_eq!(V::LANES, N);
        let mut out = [T::zero(); N];
        V::store(&mut out, value);
        out
    }

    #[test]
    fn multiply_add_respects_target() {
        // The product rounds to 1 unless it is fused.
        let e = f32::EPSILON;
        let x = F32::splat(1.0 + e).mul_add(F32::splat(1.0 - e), F32::splat(-1.0));
        assert_eq!(lanes(x), [if FUSED { -e * e } else { 0.0 }; F32::LANES]);
        let e = f64::EPSILON;
        let x = F64::splat(1.0 + e).mul_add(F64::splat(1.0 - e), F64::splat(-1.0));
        assert_eq!(lanes(x), [if FUSED { -e * e } else { 0.0 }; F64::LANES]);
    }

    fn reverse<T: FftScalar, V: Vector<T>>(value: V) -> V {
        value.pick(value, |i| V::LANES - 1 - i)
    }

    #[test]
    fn reverses_all_lanes() {
        let mut input: [f32; F32::LANES] = from_fn(|i| i as f32);
        let output = lanes(reverse(F32::load(&input)));
        input.reverse();
        assert_eq!(input, output);
        let mut input: [f64; F64::LANES] = from_fn(|i| i as f64);
        let output = lanes(reverse(F64::load(&input)));
        input.reverse();
        assert_eq!(input, output);
    }

    #[test]
    fn split_preserves_sample_pairs() {
        fn check<T: FftScalar + core::fmt::Debug, const N: usize>() {
            let input = from_fn(|i| {
                crate::Complex::new(T::from(2 * i).unwrap(), T::from(2 * i + 1).unwrap())
            });
            let [re, im] = T::Simd::split_lanes(super::load_samples::<T, _, N>(&input));
            let real: [T; N] = lanes(re);
            let imag: [T; N] = lanes(im);
            for i in 0..N {
                let sample = input[super::lane_order(i, N, T::Simd::HALF)];
                assert_eq!((real[i], imag[i]), (sample.re, sample.im));
            }
            let mut output = [input[0]; N];
            super::store_samples(T::Simd::join_lanes([re, im]), &mut output);
            assert_eq!(output, input);
        }
        check::<f32, { F32::LANES }>();
        check::<f64, { F64::LANES }>();
    }

    #[test]
    fn transposes_scalars_and_whole_samples() {
        fn check<T: FftScalar + core::fmt::Debug, const N: usize, const S: usize>() {
            let rows: [T::Simd; N] = from_fn(|i| {
                let row: [T; N] = from_fn(|j| T::from(i * N + j).unwrap());
                assert_eq!(N, T::Simd::LANES);
                T::Simd::load(&row)
            });
            for (i, row) in T::Simd::transpose(rows).into_iter().enumerate() {
                let expected: [T; N] = from_fn(|j| T::from(j * N + i).unwrap());
                assert_eq!(lanes(row), expected);
            }
            let samples = *rows.first_chunk::<S>().unwrap();
            for (i, row) in T::Simd::transpose_samples(samples).into_iter().enumerate() {
                let expected: [T; N] = from_fn(|j| T::from((j / 2) * N + 2 * i + j % 2).unwrap());
                assert_eq!(lanes(row), expected);
            }
        }
        check::<f32, { F32::LANES }, { F32::LANES / 2 }>();
        check::<f64, { F64::LANES }, { F64::LANES / 2 }>();
    }
}
