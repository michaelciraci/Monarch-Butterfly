//! Vector types for the compilation target. Wide vectors need AVX at compile
//! time. AVX targets also use the 128-bit types for narrow tails.
use crate::FftScalar;
use core::mem::MaybeUninit;
use core::ops::{Add, Mul, Sub};
use num_complex::Complex;

/// A vector of scalars with elementwise `+`, `-` and `*`.
///
/// This is public only because it appears in the hidden `FftScalar` extension
/// point. Downstream scalar implementations can use `ScalarBackend<T>`.
#[doc(hidden)]
pub trait SimdBackend<T: FftScalar>:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self>
{
    const LANES: usize;
    /// Lanes in 128 bits. AVX shuffles faster within each half of a register.
    #[doc(hidden)]
    const HALF: usize = 16 / size_of::<T>();
    /// A 128-bit vector for partial groups, or the same type if already narrow.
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
    /// Repeats one sample across the register.
    #[inline(always)]
    fn splat_sample(_value: &Complex<T>) -> Self {
        unreachable!("one lane cannot hold a sample")
    }
    /// The sample in the first two lanes.
    #[inline(always)]
    fn first_sample(self) -> Complex<T> {
        unreachable!("one lane cannot hold a sample")
    }
    /// `self * b + c`, fused where the target can.
    fn mul_add(self, b: Self, c: Self) -> Self;
    /// Changes the sign of the even lanes, or of the odd ones.
    fn negate_alternate<const EVEN: bool>(self) -> Self;
    /// Lane i of the result is lane `from(i)` of `self` followed by `other`.
    /// `from` must depend only on i, so that it becomes one fixed shuffle.
    fn pick(self, other: Self, from: impl Fn(usize) -> usize) -> Self;

    /// Alternates the lanes of two vectors, within each 128-bit half. The first
    /// result takes the low lanes of each half and the second the high ones.
    fn interleave(self, other: Self) -> (Self, Self);
    /// Pairs the low 128-bit halves of two vectors, and the high ones. A
    /// 128-bit vector has only one half and stays as it is.
    #[inline(always)]
    fn pair_halves(self, other: Self) -> (Self, Self) {
        (self, other)
    }
    /// Lane j of row i becomes lane i of row j. Takes one row per lane.
    fn transpose<const R: usize>(rows: [Self; R]) -> [Self; R];
    /// The same for rows of interleaved samples, which take two lanes each.
    /// Only AVX f32 uses them.
    #[inline(always)]
    fn transpose_samples<const R: usize>(_rows: [Self; R]) -> [Self; R] {
        unreachable!("no kernel transposes interleaved samples of this type")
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

    /// The sample in lane i after `split_lanes`: each half of a register takes
    /// its samples from the same half of both inputs.
    #[inline(always)]
    fn order(i: usize) -> usize {
        lane_order(i, Self::LANES, Self::HALF)
    }
    /// Real and imaginary parts of `LANES` interleaved samples, in `order`.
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
    /// Like `split_lanes`, with the samples in their natural order.
    #[inline(always)]
    fn split([a, b]: [Self; 2]) -> [Self; 2] {
        let (a, b) = a.pair_halves(b);
        Self::split_lanes([a, b])
    }
    /// The inverse of `split`.
    #[inline(always)]
    fn join(parts: [Self; 2]) -> [Self; 2] {
        let [a, b] = Self::join_lanes(parts);
        let (a, b) = a.pair_halves(b);
        [a, b]
    }
}

/// `SimdBackend::order` as a const function. It is its own inverse.
pub(crate) const fn lane_order(i: usize, lanes: usize, half: usize) -> usize {
    let run = half / 2;
    i / half * run + i % half / run * (lanes / 2) + i % run
}

/// Scalar multiply-add for butterflies and vector tails. x86 without FMA would
/// turn a fused operation into a library call costing several nanoseconds, so
/// it multiplies and then adds, as the vector backends do there.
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

/// `a * b + c` with one rounding. `Float::mul_add` calls a software routine
/// unless num-traits has its `std` feature, and `core` has no stable one.
/// Other targets keep that default.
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

/// The two registers that W adjacent samples fill.
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
#[inline(always)]
pub(crate) fn load_samples<T: FftScalar, B: SimdBackend<T>, const W: usize>(
    x: &[Complex<T>; W],
) -> [B; 2] {
    const { assert!(B::LANES == W) }
    let ptr = x.as_ptr().cast::<T>();
    // SAFETY: Complex<T> is a repr(C) pair, so the array holds 2W scalars.
    unsafe { [B::load(ptr), B::load(ptr.add(W))] }
}

/// The inverse of `load_samples`.
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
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
/// With AVX2, LLVM turns the plain loop into gather instructions, which are
/// several times slower than separate loads on some CPUs. It leaves whole
/// 128-bit vectors alone.
#[inline(always)]
pub(crate) fn gather<T: FftScalar>(
    input: &[Complex<T>],
    order: &[usize],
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
            let [a, b] = [&raw const input[at[0]], &raw const input[at[1]]];
            // SAFETY: The size selects the scalar type. Each pointer reads or
            // writes whole samples inside checked references.
            unsafe {
                if size_of::<Complex<T>>() == 8 {
                    // Complex<f32> is only 4-byte aligned.
                    let [a, b] = [a, b].map(|x| x.cast::<f64>().read_unaligned());
                    let pair = _mm_setr_pd(a, b);
                    _mm_storeu_pd(out.as_mut_ptr().cast(), pair);
                } else if size_of::<Complex<T>>() == 16 {
                    let [x, y]: [*mut __m128d; 2] =
                        [out.as_mut_ptr().cast(), (&raw mut out[1]).cast()];
                    _mm_storeu_pd(x.cast(), _mm_loadu_pd(a.cast()));
                    _mm_storeu_pd(y.cast(), _mm_loadu_pd(b.cast()));
                } else {
                    *out = [*a, *b].map(MaybeUninit::new);
                }
            }
        }
    }
    #[cfg(not(all(target_arch = "x86_64", target_feature = "avx2")))]
    for (&at, out) in order.iter().zip(out) {
        out.write(input[at]);
    }
}

/// Writes sample i, given as separate parts, to `out[order[i]]`.
#[inline(always)]
pub(crate) fn scatter<T: FftScalar, const N: usize>(
    parts: &[[T; N]; 2],
    order: &[usize],
    out: &mut [Complex<T>],
) {
    let [re, im] = parts;
    for (&at, (&re, &im)) in order.iter().zip(re.iter().zip(im)) {
        out[at] = Complex::new(re, im);
    }
}

/// One-lane vector used on unsupported architectures and by downstream
/// `FftScalar` implementations that do not provide a vector type.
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
    fn negate_alternate<const EVEN: bool>(self) -> Self {
        if EVEN {
            Self(-self.0)
        } else {
            self
        }
    }
    #[inline(always)]
    fn pick(self, other: Self, from: impl Fn(usize) -> usize) -> Self {
        if from(0) == 0 {
            self
        } else {
            other
        }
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

#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
mod interleaved;
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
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

#[cfg(all(test, target_arch = "x86_64", target_feature = "avx"))]
mod avx_audit_tests {
    use super::SimdBackend;
    #[test]
    fn multiply_add_respects_target() {
        let a32 = 1.0_f32 + f32::EPSILON;
        let b32 = 1.0_f32 - f32::EPSILON;
        let a64 = 1.0_f64 + f64::EPSILON;
        let b64 = 1.0_f64 - f64::EPSILON;
        let mut out32 = [0.0_f32; 8];
        let mut out64 = [0.0_f64; 4];
        // SAFETY: the arrays have the full lane counts and AVX is enabled.
        unsafe {
            let value = super::F32::mul_add(
                super::F32::splat(a32),
                super::F32::splat(b32),
                super::F32::splat(-1.0),
            );
            super::F32::store(out32.as_mut_ptr(), value);
            let value = super::F64::mul_add(
                super::F64::splat(a64),
                super::F64::splat(b64),
                super::F64::splat(-1.0),
            );
            super::F64::store(out64.as_mut_ptr(), value);
        }
        assert_ne!(a32.mul_add(b32, -1.0), 0.0);
        assert_ne!(a64.mul_add(b64, -1.0), 0.0);
        if cfg!(target_feature = "fma") {
            assert_eq!(out32, [a32.mul_add(b32, -1.0); 8]);
            assert_eq!(out64, [a64.mul_add(b64, -1.0); 4]);
        } else {
            assert_eq!(out32, [0.0; 8]);
            assert_eq!(out64, [0.0; 4]);
        }
    }

    #[test]
    fn reverses_all_lanes() {
        let f32_input = [0.0_f32, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0];
        let f64_input = [0.0_f64, 1.0, 2.0, 3.0];
        let mut f32_output = [0.0; 8];
        let mut f64_output = [0.0; 4];
        // SAFETY: AVX is enabled and both arrays contain the full lane count.
        unsafe {
            let value = super::F32::load(f32_input.as_ptr());
            super::F32::store(f32_output.as_mut_ptr(), super::F32::reverse_lanes(value));
            let value = super::F64::load(f64_input.as_ptr());
            super::F64::store(f64_output.as_mut_ptr(), super::F64::reverse_lanes(value));
        }
        assert_eq!(f32_output, [7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 1.0, 0.0]);
        assert_eq!(f64_output, [3.0, 2.0, 1.0, 0.0]);
    }
}

#[cfg(all(test, target_arch = "x86_64", not(target_feature = "avx")))]
mod avx_audit_fallback_tests {
    use super::SimdBackend;

    #[test]
    fn generic_target_keeps_sse2_lanes() {
        assert_eq!(<super::F32 as SimdBackend<f32>>::LANES, 4);
        assert_eq!(<super::F64 as SimdBackend<f64>>::LANES, 2);
    }
}
