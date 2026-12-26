//! Vector types, chosen at compile time.
use crate::FftScalar;
use crate::factors::Below;
use crate::scalar::Arithmetic;
use core::mem::MaybeUninit;
use core::ops::{Add, Mul, Sub};
use num_complex::Complex;

/// A vector of scalars. Public only because `Arithmetic` names it.
pub trait SimdBackend<T: Arithmetic>:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self>
{
    const LANES: usize;
    /// Lanes in 128 bits, the unit of AVX shuffles.
    const HALF: usize = 16 / size_of::<T>();
    /// A 128-bit vector, for partial groups.
    type Narrow: SimdBackend<T>;

    /// # Safety
    /// `ptr` must point to at least `LANES` initialized, readable values
    /// aligned for `T`. No additional vector alignment is required.
    unsafe fn load(ptr: *const T) -> Self;
    /// # Safety
    /// `ptr` must be valid for writing `LANES` consecutive values aligned
    /// for `T`. The destination may be uninitialized.
    unsafe fn store(ptr: *mut T, value: Self);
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

    /// Alternates the lanes of two vectors, within each 128-bit half.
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

    #[inline(always)]
    fn reverse_lanes(self) -> Self {
        self.pick(
            self,
            #[inline(always)]
            |i| Self::LANES - 1 - i,
        )
    }
    /// Swaps the two parts of each interleaved sample.
    #[inline(always)]
    fn swap_parts(self) -> Self {
        self.pick(
            self,
            #[inline(always)]
            |i| i ^ 1,
        )
    }

    /// The sample in lane i after `split_lanes`.
    #[inline(always)]
    fn order(i: usize) -> usize {
        lane_order(i, Self::LANES, Self::HALF)
    }
    /// Real and imaginary parts of `LANES` samples, in `order`.
    #[inline(always)]
    fn split_lanes([a, b]: [Self; 2]) -> [Self; 2] {
        [
            a.pick(
                b,
                #[inline(always)]
                |i| 2 * Self::order(i),
            ),
            a.pick(
                b,
                #[inline(always)]
                |i| 2 * Self::order(i) + 1,
            ),
        ]
    }
    /// The inverse of `split_lanes`.
    #[inline(always)]
    fn join_lanes([re, im]: [Self; 2]) -> [Self; 2] {
        let (a, b) = re.interleave(im);
        [a, b]
    }
}

/// `SimdBackend::order` for const evaluation. It is its own inverse.
pub(crate) const fn lane_order(i: usize, lanes: usize, half: usize) -> usize {
    let run = half / 2;
    i / half * run + i % half / run * (lanes / 2) + i % run
}

/// `a * b + c`. Without FMA, x86 would call a slow library routine to fuse it.
#[inline(always)]
pub(crate) fn mul_add<T: FftScalar>(a: T, b: T, c: T) -> T {
    if cfg!(all(
        any(target_arch = "x86", target_arch = "x86_64"),
        not(target_feature = "fma")
    )) {
        a * b + c
    } else {
        a.fused_mul_add(b, c)
    }
}

/// `Float::mul_add` runs in software without num-traits/std.
macro_rules! fused_mul_add {
    ($x86:ident, $set:ident, $get:ident, $neon:ident, $dup:ident) => {
        #[cfg(all(target_arch = "x86_64", target_feature = "fma"))]
        #[inline(always)]
        fn fused_mul_add(self, b: Self, c: Self) -> Self {
            use core::arch::x86_64::*;
            // SAFETY: the target has FMA.
            unsafe { $get($x86($set(self), $set(b), $set(c))) }
        }

        #[cfg(target_arch = "aarch64")]
        #[inline(always)]
        fn fused_mul_add(self, b: Self, c: Self) -> Self {
            use core::arch::aarch64::*;
            // SAFETY: AArch64 builds have NEON, as the vector backend requires.
            unsafe { $neon::<0>(c, self, $dup(b)) }
        }
    };
}
pub(crate) use fused_mul_add;

/// The two registers that W samples fill.
#[inline(always)]
pub(crate) fn load_samples<T: FftScalar, B: SimdBackend<T>, const W: usize>(
    x: &[Complex<T>; W],
) -> [B; 2] {
    const { assert!(B::LANES == W) }
    let ptr = x.as_ptr().cast::<T>();
    // SAFETY: Complex<T> is a repr(C) pair, so the array holds 2W scalars.
    unsafe { [B::load(ptr), B::load(ptr.add(W))] }
}

#[inline(always)]
pub(crate) fn store_samples<T: FftScalar, B: SimdBackend<T>, const W: usize>(
    [a, b]: [B; 2],
    x: &mut [Complex<T>; W],
) {
    const { assert!(B::LANES == W) }
    let ptr = x.as_mut_ptr().cast::<T>();
    // SAFETY: Complex<T> is a repr(C) pair, so the array holds 2W scalars.
    unsafe {
        B::store(ptr, a);
        B::store(ptr.add(W), b);
    }
}

/// Copies `input[order[i]]` to `out[i]` and initializes all of `out`.
///
/// Not a plain loop on AVX2, where LLVM would use slow gather instructions.
#[inline(always)]
pub(crate) fn gather<T: FftScalar, const N: usize>(
    input: &[Complex<T>; N],
    order: &[Below<N>],
    out: &mut [MaybeUninit<Complex<T>>],
) {
    assert_eq!(order.len(), out.len());
    #[cfg(all(target_arch = "x86_64", target_feature = "avx2"))]
    {
        use core::arch::x86_64::*;
        assert!(order.len().is_multiple_of(2));
        for (at, out) in order
            .as_chunks::<2>()
            .0
            .iter()
            .zip(out.as_chunks_mut::<2>().0)
        {
            let [a, b] = [&raw const input[at[0].get()], &raw const input[at[1].get()]];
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
        out.write(input[at.get()]);
    }
}

/// Writes sample i to `out[order[i]]`.
#[inline(always)]
pub(crate) fn scatter<T: FftScalar, const N: usize>(
    parts: &[[T; N]; 2],
    order: &[Below<N>],
    out: &mut [Complex<T>; N],
) {
    let [re, im] = parts;
    for (&at, (&re, &im)) in order.iter().zip(re.iter().zip(im)) {
        out[at.get()] = Complex::new(re, im);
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

impl<T: FftScalar> SimdBackend<T> for ScalarBackend<T> {
    const LANES: usize = 1;
    type Narrow = Self;

    #[inline(always)]
    unsafe fn load(ptr: *const T) -> Self {
        // SAFETY: The caller guarantees one initialized scalar is available.
        Self(unsafe { ptr.read() })
    }
    #[inline(always)]
    unsafe fn store(ptr: *mut T, value: Self) {
        // SAFETY: The caller guarantees one writable scalar is available.
        unsafe { ptr.write(value.0) };
    }
    #[inline(always)]
    fn splat(value: T) -> Self {
        Self(value)
    }
    #[inline(always)]
    fn mul_add(self, b: Self, c: Self) -> Self {
        Self(mul_add(self.0, b.0, c.0))
    }
    #[inline(always)]
    fn neg_mul_add(self, b: Self, c: Self) -> Self {
        Self(mul_add(-self.0, b.0, c.0))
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
pub(crate) use complex::{ComplexVector, Pack};

mod interleaved;
pub(crate) use interleaved::Interleaved;

#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
mod vector;
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
pub(crate) use vector::{F32, F64};
#[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
pub(crate) type F32 = ScalarBackend<f32>;
#[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
pub(crate) type F64 = ScalarBackend<f64>;

// Always false outside x86.
pub(crate) const USE_FMA: bool = cfg!(all(target_feature = "avx", target_feature = "fma"));

#[cfg(all(test, target_arch = "x86_64"))]
mod tests {
    use super::{F32, F64, FftScalar, SimdBackend, USE_FMA};
    use core::array::from_fn;

    const WIDTH: usize = if cfg!(target_feature = "avx") { 4 } else { 2 };

    fn lanes<T: FftScalar, V: SimdBackend<T>, const N: usize>(value: V) -> [T; N] {
        assert_eq!(V::LANES, N);
        let mut out = [T::zero(); N];
        // SAFETY: The array holds every lane.
        unsafe { V::store(out.as_mut_ptr(), value) };
        out
    }

    #[test]
    fn multiply_add_respects_target() {
        // The product rounds to 1 unless it is fused.
        let e = f32::EPSILON;
        let x = F32::splat(1.0 + e).mul_add(F32::splat(1.0 - e), F32::splat(-1.0));
        assert_eq!(lanes(x), [if USE_FMA { -e * e } else { 0.0 }; 2 * WIDTH]);
        let e = f64::EPSILON;
        let x = F64::splat(1.0 + e).mul_add(F64::splat(1.0 - e), F64::splat(-1.0));
        assert_eq!(lanes(x), [if USE_FMA { -e * e } else { 0.0 }; WIDTH]);
    }

    #[test]
    fn reverses_all_lanes() {
        let mut input: [f32; 2 * WIDTH] = from_fn(|i| i as f32);
        // SAFETY: The array fills one register.
        let output = lanes(unsafe { F32::load(input.as_ptr()) }.reverse_lanes());
        input.reverse();
        assert_eq!(input, output);
        let mut input: [f64; WIDTH] = from_fn(|i| i as f64);
        // SAFETY: As above.
        let output = lanes(unsafe { F64::load(input.as_ptr()) }.reverse_lanes());
        input.reverse();
        assert_eq!(input, output);
    }
}
