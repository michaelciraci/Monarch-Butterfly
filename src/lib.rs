#![cfg_attr(not(feature = "std"), no_std)]

use core::mem::MaybeUninit;
use num_complex::Complex;
use num_traits::{Float, FloatConst};

const MAX_LEN: usize = 200;
const MAX_ODD_HALF: usize = MAX_LEN / 2;
const MAX_FACTORS: usize = 8;
const MAX_SIMD_LANES: usize = 16;
const MAX_CONV_LEN: usize = 512;

/// Writes the forward FFT of `input` into `output`, leaving `input` unchanged.
///
/// `N` must be between 1 and 200 inclusive. Every output sample is overwritten.
///
/// # Panics
/// Panics if either slice has a length other than `N`.
#[inline(always)]
pub fn fft<const N: usize, T: FftRoots<N>>(input: &[Complex<T>], output: &mut [Complex<T>]) {
    transform::<N, false, T>(input, output)
}

/// Writes the unnormalized inverse FFT of `input` into `output`.
///
/// `N` must be between 1 and 200 inclusive. A forward transform followed by
/// this inverse scales each input sample by `N`.
///
/// # Panics
/// Panics if either slice has a length other than `N`.
#[inline(always)]
pub fn ifft<const N: usize, T: FftRoots<N>>(input: &[Complex<T>], output: &mut [Complex<T>]) {
    transform::<N, true, T>(input, output)
}

#[inline(always)]
fn transform<const N: usize, const INVERSE: bool, T: FftRoots<N>>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    const {
        assert!(N >= 1 && N <= MAX_LEN, "FFT size must be between 1 and 200");
    }
    let input: &[_; N] = input.try_into().expect("input length must match FFT size");
    let output: &mut [_; N] = output
        .try_into()
        .expect("output length must match FFT size");

    #[cfg(feature = "plan-lab")]
    if let Some(run) = const { interleaved::lab_kernel::<T, N, INVERSE>() } {
        return run(input, output);
    }

    if let Some(run) = const {
        if FftPlan::<N, INVERSE>::direct_row::<T>() {
            type Kernel<S, const M: usize> = fn(&[Complex<S>; M], &mut [Complex<S>; M]);
            Some(interleaved::direct::<T, N, INVERSE> as Kernel<T, N>)
        } else {
            None
        }
    } {
        return run(input, output);
    }

    // Keep interleaved passes inlined through the caller's final stores.
    if const {
        matches!(
            FftPlan::<N, INVERSE>::algorithm::<T>(),
            Algorithm::Interleaved
        )
    } {
        interleaved::apply::<T, N, INVERSE, false>(input, output);
        return;
    }
    if const { prefer_interleaved_rader::<T>(N, T::Simd::LANES) }
        && T::try_interleaved_rader::<INVERSE>(input, output)
    {
        return;
    }
    FftPlan::<N, INVERSE>::apply_complex(input, output)
}

/// Scalar operations required by the fixed-size FFT kernels.
#[doc(hidden)]
pub trait FftScalar: Float + FloatConst {
    const HALF: Self;
    const SQRT3_OVER_2: Self;
    /// Whether measured large-prime Rader dispatch is suitable for this scalar.
    #[doc(hidden)]
    const PREFER_LARGE_RADER: bool = false;
    #[doc(hidden)]
    const PREFER_DIRECT_FIVE: bool = false;
    #[doc(hidden)]
    const PREFER_DIRECT_ODD_F64: bool = false;
    type Simd: SimdBackend<Self>;

    /// Converts a compile-time f64 coefficient to this scalar type.
    fn from_f64(v: f64) -> Self;

    /// Adds while permitting algebraic reassociation by the compiler.
    fn algebraic_add(self, rhs: Self) -> Self {
        self + rhs
    }

    /// Subtracts while permitting algebraic reassociation by the compiler.
    fn algebraic_sub(self, rhs: Self) -> Self {
        self - rhs
    }

    /// Multiplies while permitting algebraic reassociation by the compiler.
    fn algebraic_mul(self, rhs: Self) -> Self {
        self * rhs
    }

    /// Uses a fused multiply-add for f32 and relaxed multiply-add for f64.
    fn kernel_mul_add(self, rhs: Self, addend: Self) -> Self {
        self.mul_add(rhs, addend)
    }
}

impl FftScalar for f32 {
    const HALF: Self = 0.5;
    const SQRT3_OVER_2: Self = (trig_const::sqrt(3.0) / 2.0) as f32;
    const PREFER_DIRECT_FIVE: bool = true;
    type Simd = F32Backend;

    #[inline(always)]
    fn from_f64(v: f64) -> Self {
        v as f32
    }
}

impl FftScalar for f64 {
    const HALF: Self = 0.5;
    const SQRT3_OVER_2: Self = trig_const::sqrt(3.0) / 2.0;
    const PREFER_LARGE_RADER: bool = true;
    const PREFER_DIRECT_ODD_F64: bool = true;
    type Simd = F64Backend;

    #[inline(always)]
    fn from_f64(v: f64) -> Self {
        v
    }

    #[inline(always)]
    fn algebraic_add(self, rhs: Self) -> Self {
        f64::algebraic_add(self, rhs)
    }

    #[inline(always)]
    fn algebraic_sub(self, rhs: Self) -> Self {
        f64::algebraic_sub(self, rhs)
    }

    #[inline(always)]
    fn algebraic_mul(self, rhs: Self) -> Self {
        f64::algebraic_mul(self, rhs)
    }

    #[inline(always)]
    fn kernel_mul_add(self, rhs: Self, addend: Self) -> Self {
        f64::algebraic_add(f64::algebraic_mul(self, rhs), addend)
    }
}

type ScalarBackendOf<T> = <T as FftScalar>::Simd;

/// Low-level vector operations used by FFT butterfly kernels.
///
/// This is public only because it appears in the hidden `FftScalar` extension
/// point. Downstream scalar implementations can use `ScalarBackend<T>`.
#[doc(hidden)]
pub trait SimdBackend<T: FftScalar> {
    type Vector: Copy;
    const LANES: usize;

    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx",
        not(feature = "simd-audit-sse2")
    ))]
    /// A narrower backend for a partial vector. The default leaves the
    /// remainder to the scalar loop. The marker carries only a type.
    #[inline(always)]
    fn narrow() -> core::marker::PhantomData<impl SimdBackend<T>>
    where
        Self: Sized,
    {
        core::marker::PhantomData::<Self>
    }

    unsafe fn load(ptr: *const T) -> Self::Vector;

    /// Multiply four interleaved samples by -i (forward) or i (inverse).
    #[inline(always)]
    fn rotate4<const INVERSE: bool>(row: [Complex<T>; 4]) -> [Complex<T>; 4] {
        row.map(|x| {
            if INVERSE {
                Complex::new(-x.im, x.re)
            } else {
                Complex::new(x.im, -x.re)
            }
        })
    }

    /// Transpose four interleaved rows, keeping real and imaginary parts together.
    #[inline(always)]
    fn transpose4(rows: [[Complex<T>; 4]; 4]) -> [[Complex<T>; 4]; 4] {
        core::array::from_fn(|i| core::array::from_fn(|j| rows[j][i]))
    }

    unsafe fn store(ptr: *mut T, value: Self::Vector);
    fn splat(value: T) -> Self::Vector;
    fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector;
    fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector;
    fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector;
    fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector;
    fn reverse_lanes(value: Self::Vector) -> Self::Vector;
}

/// One-lane backend used on unsupported architectures and by downstream
/// `FftScalar` implementations that do not provide a vector backend.
#[doc(hidden)]
pub struct ScalarBackend<T>(core::marker::PhantomData<T>);

impl<T: FftScalar> SimdBackend<T> for ScalarBackend<T> {
    type Vector = [T; 1];
    const LANES: usize = 1;

    #[inline(always)]
    unsafe fn load(ptr: *const T) -> Self::Vector {
        // SAFETY: The caller guarantees one initialized scalar is available.
        [unsafe { ptr.read() }]
    }

    #[inline(always)]
    unsafe fn store(ptr: *mut T, value: Self::Vector) {
        // SAFETY: The caller guarantees one writable scalar is available.
        unsafe { ptr.write(value[0]) };
    }

    #[inline(always)]
    fn splat(value: T) -> Self::Vector {
        [value]
    }

    #[inline(always)]
    fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        [a[0] + b[0]]
    }

    #[inline(always)]
    fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        [a[0] - b[0]]
    }

    #[inline(always)]
    fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
        [a[0] * b[0]]
    }

    #[inline(always)]
    fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
        [a[0].mul_add(b[0], c[0])]
    }

    #[inline(always)]
    fn reverse_lanes(value: Self::Vector) -> Self::Vector {
        value
    }
}

#[cfg(target_arch = "aarch64")]
mod simd_backend {
    use super::SimdBackend;
    use core::arch::aarch64::*;

    pub struct F32;
    pub struct F64;

    impl SimdBackend<f32> for F32 {
        type Vector = float32x4_t;
        const LANES: usize = 4;

        #[inline(always)]
        unsafe fn load(ptr: *const f32) -> Self::Vector {
            // SAFETY: The caller guarantees four initialized contiguous lanes.
            unsafe { vld1q_f32(ptr) }
        }

        #[inline(always)]
        unsafe fn store(ptr: *mut f32, value: Self::Vector) {
            // SAFETY: The caller guarantees four writable contiguous lanes.
            unsafe { vst1q_f32(ptr, value) };
        }

        #[inline(always)]
        fn splat(value: f32) -> Self::Vector {
            unsafe { vdupq_n_f32(value) }
        }
        #[inline(always)]
        fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            unsafe { vaddq_f32(a, b) }
        }
        #[inline(always)]
        fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            unsafe { vsubq_f32(a, b) }
        }
        #[inline(always)]
        fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            unsafe { vmulq_f32(a, b) }
        }
        #[inline(always)]
        fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
            unsafe { vfmaq_f32(c, a, b) }
        }
        #[inline(always)]
        fn reverse_lanes(value: Self::Vector) -> Self::Vector {
            unsafe {
                let reversed_pairs = vrev64q_f32(value);
                vextq_f32(reversed_pairs, reversed_pairs, 2)
            }
        }
    }

    impl SimdBackend<f64> for F64 {
        type Vector = float64x2_t;
        const LANES: usize = 2;

        #[inline(always)]
        unsafe fn load(ptr: *const f64) -> Self::Vector {
            // SAFETY: The caller guarantees two initialized contiguous lanes.
            unsafe { vld1q_f64(ptr) }
        }

        #[inline(always)]
        unsafe fn store(ptr: *mut f64, value: Self::Vector) {
            // SAFETY: The caller guarantees two writable contiguous lanes.
            unsafe { vst1q_f64(ptr, value) };
        }

        #[inline(always)]
        fn splat(value: f64) -> Self::Vector {
            unsafe { vdupq_n_f64(value) }
        }
        #[inline(always)]
        fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            unsafe { vaddq_f64(a, b) }
        }
        #[inline(always)]
        fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            unsafe { vsubq_f64(a, b) }
        }
        #[inline(always)]
        fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            unsafe { vmulq_f64(a, b) }
        }
        #[inline(always)]
        fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
            unsafe { vfmaq_f64(c, a, b) }
        }
        #[inline(always)]
        fn reverse_lanes(value: Self::Vector) -> Self::Vector {
            unsafe { vextq_f64(value, value, 1) }
        }
    }
}

// The AVX-only benchmark separates vector width from fused arithmetic.
// SSE2 overrides both features when all audit switches are enabled.
#[cfg(target_arch = "x86_64")]
const USE_FMA: bool = cfg!(all(
    target_feature = "avx",
    target_feature = "fma",
    not(feature = "simd-audit-sse2"),
    any(not(feature = "simd-audit-avx"), feature = "simd-audit-fma")
));

#[cfg(all(
    target_arch = "x86_64",
    any(feature = "simd-audit-sse2", not(target_feature = "avx"))
))]
use sse_backend as simd_backend;

#[cfg(target_arch = "x86_64")]
mod sse_backend {
    use super::SimdBackend;
    use core::arch::x86_64::*;

    pub struct F32;
    pub struct F64;

    impl SimdBackend<f32> for F32 {
        type Vector = __m128;
        const LANES: usize = 4;

        #[inline(always)]
        unsafe fn load(ptr: *const f32) -> Self::Vector {
            // SAFETY: SSE2 is guaranteed on x86_64 and the caller provides four lanes.
            unsafe { _mm_loadu_ps(ptr) }
        }

        #[inline(always)]
        unsafe fn store(ptr: *mut f32, value: Self::Vector) {
            // SAFETY: The caller guarantees four writable contiguous lanes.
            unsafe { _mm_storeu_ps(ptr, value) };
        }

        #[inline(always)]
        fn splat(value: f32) -> Self::Vector {
            // SAFETY: SSE and SSE2 are guaranteed on x86_64.
            unsafe { _mm_set1_ps(value) }
        }
        #[inline(always)]
        fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            // SAFETY: SSE and SSE2 are guaranteed on x86_64.
            unsafe { _mm_add_ps(a, b) }
        }
        #[inline(always)]
        fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            // SAFETY: SSE and SSE2 are guaranteed on x86_64.
            unsafe { _mm_sub_ps(a, b) }
        }
        #[inline(always)]
        fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            // SAFETY: SSE and SSE2 are guaranteed on x86_64.
            unsafe { _mm_mul_ps(a, b) }
        }
        #[inline(always)]
        fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
            // SAFETY: USE_FMA requires target FMA support. The backend
            // selection guarantees the other vector operations.
            unsafe {
                if super::USE_FMA {
                    _mm_fmadd_ps(a, b, c)
                } else {
                    _mm_add_ps(_mm_mul_ps(a, b), c)
                }
            }
        }
        #[inline(always)]
        fn reverse_lanes(value: Self::Vector) -> Self::Vector {
            // SAFETY: SSE and SSE2 are guaranteed on x86_64.
            unsafe { _mm_shuffle_ps(value, value, 0b0001_1011) }
        }
    }

    impl SimdBackend<f64> for F64 {
        type Vector = __m128d;
        const LANES: usize = 2;

        #[inline(always)]
        unsafe fn load(ptr: *const f64) -> Self::Vector {
            // SAFETY: SSE2 is guaranteed on x86_64 and the caller provides two lanes.
            unsafe { _mm_loadu_pd(ptr) }
        }

        #[inline(always)]
        unsafe fn store(ptr: *mut f64, value: Self::Vector) {
            // SAFETY: The caller guarantees two writable contiguous lanes.
            unsafe { _mm_storeu_pd(ptr, value) };
        }

        #[inline(always)]
        fn splat(value: f64) -> Self::Vector {
            // SAFETY: SSE and SSE2 are guaranteed on x86_64.
            unsafe { _mm_set1_pd(value) }
        }
        #[inline(always)]
        fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            // SAFETY: SSE and SSE2 are guaranteed on x86_64.
            unsafe { _mm_add_pd(a, b) }
        }
        #[inline(always)]
        fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            // SAFETY: SSE and SSE2 are guaranteed on x86_64.
            unsafe { _mm_sub_pd(a, b) }
        }
        #[inline(always)]
        fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            // SAFETY: SSE and SSE2 are guaranteed on x86_64.
            unsafe { _mm_mul_pd(a, b) }
        }
        #[inline(always)]
        fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
            // SAFETY: USE_FMA requires target FMA support. The backend
            // selection guarantees the other vector operations.
            unsafe {
                if super::USE_FMA {
                    _mm_fmadd_pd(a, b, c)
                } else {
                    _mm_add_pd(_mm_mul_pd(a, b), c)
                }
            }
        }
        #[inline(always)]
        fn reverse_lanes(value: Self::Vector) -> Self::Vector {
            // SAFETY: SSE and SSE2 are guaranteed on x86_64.
            unsafe { _mm_shuffle_pd(value, value, 0b01) }
        }
    }
}

// Select wide vectors only when the compilation target guarantees AVX.
#[cfg(all(
    target_arch = "x86_64",
    not(feature = "simd-audit-sse2"),
    target_feature = "avx"
))]
mod simd_backend {
    use super::SimdBackend;
    use core::arch::x86_64::*;

    pub struct F32;
    pub struct F64;

    impl SimdBackend<f32> for F32 {
        type Vector = __m256;
        const LANES: usize = 8;

        #[inline(always)]
        fn narrow() -> core::marker::PhantomData<impl SimdBackend<f32>> {
            core::marker::PhantomData::<super::sse_backend::F32>
        }

        #[inline(always)]
        unsafe fn load(ptr: *const f32) -> Self::Vector {
            // SAFETY: AVX is enabled for this binary; the caller supplies eight lanes.
            unsafe { _mm256_loadu_ps(ptr) }
        }

        #[inline(always)]
        fn rotate4<const INVERSE: bool>(row: [super::Complex<f32>; 4]) -> [super::Complex<f32>; 4] {
            // SAFETY: AVX is enabled. Four repr(C) pairs fill a vector.
            unsafe {
                let mask = if INVERSE { [-0.0f32, 0.0] } else { [0.0, -0.0] };
                let sign: __m256 = core::mem::transmute([mask; 4]);
                let x: __m256 = core::mem::transmute(row);
                core::mem::transmute::<_, [super::Complex<f32>; 4]>(_mm256_xor_ps(
                    _mm256_permute_ps::<0xb1>(x),
                    sign,
                ))
            }
        }

        #[inline(always)]
        fn transpose4(rows: [[super::Complex<f32>; 4]; 4]) -> [[super::Complex<f32>; 4]; 4] {
            // SAFETY: AVX is enabled for this target. Each repr(C) f32 pair
            // occupies one 64-bit lane. Only shuffle its bits, never convert.
            unsafe {
                let [a, b, c, d]: [__m256d; 4] = core::mem::transmute(rows);
                let ab_even = _mm256_unpacklo_pd(a, b);
                let ab_odd = _mm256_unpackhi_pd(a, b);
                let cd_even = _mm256_unpacklo_pd(c, d);
                let cd_odd = _mm256_unpackhi_pd(c, d);
                core::mem::transmute::<[__m256d; 4], [[super::Complex<f32>; 4]; 4]>([
                    _mm256_permute2f128_pd::<0x20>(ab_even, cd_even),
                    _mm256_permute2f128_pd::<0x20>(ab_odd, cd_odd),
                    _mm256_permute2f128_pd::<0x31>(ab_even, cd_even),
                    _mm256_permute2f128_pd::<0x31>(ab_odd, cd_odd),
                ])
            }
        }

        #[inline(always)]
        unsafe fn store(ptr: *mut f32, value: Self::Vector) {
            // SAFETY: AVX is enabled and the caller supplies eight writable lanes.
            unsafe { _mm256_storeu_ps(ptr, value) }
        }
        #[inline(always)]
        fn splat(value: f32) -> Self::Vector {
            unsafe { _mm256_set1_ps(value) }
        }
        #[inline(always)]
        fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            unsafe { _mm256_add_ps(a, b) }
        }
        #[inline(always)]
        fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            unsafe { _mm256_sub_ps(a, b) }
        }
        #[inline(always)]
        fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            unsafe { _mm256_mul_ps(a, b) }
        }
        #[inline(always)]
        fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
            // SAFETY: USE_FMA requires target FMA support. The backend
            // selection guarantees the other vector operations.
            unsafe {
                if super::USE_FMA {
                    _mm256_fmadd_ps(a, b, c)
                } else {
                    _mm256_add_ps(_mm256_mul_ps(a, b), c)
                }
            }
        }
        #[inline(always)]
        fn reverse_lanes(value: Self::Vector) -> Self::Vector {
            unsafe {
                let reversed = _mm256_permute_ps(value, 0b0001_1011);
                _mm256_permute2f128_ps(reversed, reversed, 0x01)
            }
        }
    }

    impl SimdBackend<f64> for F64 {
        type Vector = __m256d;
        const LANES: usize = 4;

        #[inline(always)]
        fn narrow() -> core::marker::PhantomData<impl SimdBackend<f64>> {
            core::marker::PhantomData::<super::sse_backend::F64>
        }

        #[inline(always)]
        unsafe fn load(ptr: *const f64) -> Self::Vector {
            // SAFETY: AVX is enabled for this binary; the caller supplies four lanes.
            unsafe { _mm256_loadu_pd(ptr) }
        }

        #[inline(always)]
        fn rotate4<const INVERSE: bool>(row: [super::Complex<f64>; 4]) -> [super::Complex<f64>; 4] {
            // SAFETY: AVX is enabled. Four repr(C) pairs fill two vectors.
            unsafe {
                let mask = if INVERSE { [-0.0f64, 0.0] } else { [0.0, -0.0] };
                let sign: __m256d = core::mem::transmute([mask; 2]);
                let x: [__m256d; 2] = core::mem::transmute(row);
                let result = x.map(|v| _mm256_xor_pd(_mm256_permute_pd::<0b0101>(v), sign));
                core::mem::transmute::<_, [super::Complex<f64>; 4]>(result)
            }
        }

        #[inline(always)]
        unsafe fn store(ptr: *mut f64, value: Self::Vector) {
            // SAFETY: AVX is enabled and the caller supplies four writable lanes.
            unsafe { _mm256_storeu_pd(ptr, value) }
        }
        #[inline(always)]
        fn splat(value: f64) -> Self::Vector {
            unsafe { _mm256_set1_pd(value) }
        }
        #[inline(always)]
        fn add(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            unsafe { _mm256_add_pd(a, b) }
        }
        #[inline(always)]
        fn sub(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            unsafe { _mm256_sub_pd(a, b) }
        }
        #[inline(always)]
        fn mul(a: Self::Vector, b: Self::Vector) -> Self::Vector {
            unsafe { _mm256_mul_pd(a, b) }
        }
        #[inline(always)]
        fn mul_add(a: Self::Vector, b: Self::Vector, c: Self::Vector) -> Self::Vector {
            // SAFETY: USE_FMA requires target FMA support. The backend
            // selection guarantees the other vector operations.
            unsafe {
                if super::USE_FMA {
                    _mm256_fmadd_pd(a, b, c)
                } else {
                    _mm256_add_pd(_mm256_mul_pd(a, b), c)
                }
            }
        }
        #[inline(always)]
        fn reverse_lanes(value: Self::Vector) -> Self::Vector {
            unsafe {
                let reversed = _mm256_permute_pd(value, 0b0101);
                _mm256_permute2f128_pd(reversed, reversed, 0x01)
            }
        }
    }
}

#[cfg(all(
    test,
    target_arch = "x86_64",
    not(feature = "simd-audit-sse2"),
    target_feature = "avx"
))]
mod avx_audit_tests {
    use super::{simd_backend, Radix2Butterfly, SimdBackend, Split};

    #[test]
    fn radix4_tail_consumes_only_complete_narrow_vectors() {
        // A 48-point stage has twelve columns. The first eight are already done.
        let mut data = Split {
            re: [0.0_f32; 48],
            im: [0.0; 48],
        };
        data.re[..12].fill(1.0);
        let end = Radix2Butterfly::<48, false>::stage4_tail::<f32, _, 48>(
            &mut data,
            0,
            8,
            simd_backend::F32::narrow(),
        );
        assert_eq!(end, 12);
        for row in data.re[12..].as_chunks::<12>().0 {
            assert_eq!(&row[..8], &[0.0; 8]);
            assert_eq!(&row[8..], &[1.0; 4]);
        }
        // Three remaining columns must be left to the scalar loop.
        assert_eq!(
            Radix2Butterfly::<48, false>::stage4_tail::<f32, _, 48>(
                &mut data,
                0,
                9,
                simd_backend::F32::narrow(),
            ),
            9
        );
    }

    #[test]
    fn multiply_add_respects_target_and_override() {
        let a32 = 1.0_f32 + f32::EPSILON;
        let b32 = 1.0_f32 - f32::EPSILON;
        let a64 = 1.0_f64 + f64::EPSILON;
        let b64 = 1.0_f64 - f64::EPSILON;
        let mut out32 = [0.0_f32; 8];
        let mut out64 = [0.0_f64; 4];
        // SAFETY: the arrays have the full lane counts and AVX is enabled.
        unsafe {
            let value = simd_backend::F32::mul_add(
                simd_backend::F32::splat(a32),
                simd_backend::F32::splat(b32),
                simd_backend::F32::splat(-1.0),
            );
            simd_backend::F32::store(out32.as_mut_ptr(), value);
            let value = simd_backend::F64::mul_add(
                simd_backend::F64::splat(a64),
                simd_backend::F64::splat(b64),
                simd_backend::F64::splat(-1.0),
            );
            simd_backend::F64::store(out64.as_mut_ptr(), value);
        }
        assert_ne!(a32.mul_add(b32, -1.0), 0.0);
        assert_ne!(a64.mul_add(b64, -1.0), 0.0);
        if cfg!(target_feature = "fma")
            && (!cfg!(feature = "simd-audit-avx") || cfg!(feature = "simd-audit-fma"))
        {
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
            let value = simd_backend::F32::load(f32_input.as_ptr());
            simd_backend::F32::store(
                f32_output.as_mut_ptr(),
                simd_backend::F32::reverse_lanes(value),
            );
            let value = simd_backend::F64::load(f64_input.as_ptr());
            simd_backend::F64::store(
                f64_output.as_mut_ptr(),
                simd_backend::F64::reverse_lanes(value),
            );
        }
        assert_eq!(f32_output, [7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 1.0, 0.0]);
        assert_eq!(f64_output, [3.0, 2.0, 1.0, 0.0]);
    }
}

#[cfg(all(
    test,
    target_arch = "x86_64",
    any(feature = "simd-audit-sse2", not(target_feature = "avx"))
))]
mod avx_audit_fallback_tests {
    use super::{simd_backend, SimdBackend};

    #[test]
    fn generic_target_keeps_sse2_lanes() {
        assert_eq!(<simd_backend::F32 as SimdBackend<f32>>::LANES, 4);
        assert_eq!(<simd_backend::F64 as SimdBackend<f64>>::LANES, 2);
    }
}

#[cfg(target_arch = "aarch64")]
type F32Backend = simd_backend::F32;
#[cfg(target_arch = "aarch64")]
type F64Backend = simd_backend::F64;
#[cfg(target_arch = "x86_64")]
type F32Backend = simd_backend::F32;
#[cfg(target_arch = "x86_64")]
type F64Backend = simd_backend::F64;
#[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
type F32Backend = ScalarBackend<f32>;
#[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
type F64Backend = ScalarBackend<f64>;

/// Compile-time roots stored in the scalar type used by an FFT plan.
#[doc(hidden)]
pub trait FftRoots<const N: usize>: FftScalar {
    const VALUES: [Complex<Self>; N];

    /// Optional native tiled kernel. Other scalar types retain their usual plan.
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    fn try_tiles<const INVERSE: bool, const H: usize, const C: usize>(
        _input: &[Complex<Self>; N],
        _output: &mut [Complex<Self>; N],
    ) -> bool {
        false
    }

    // The concrete scalar impls also have roots for the inner length.
    fn try_interleaved_rader<const INVERSE: bool>(
        _input: &[Complex<Self>; N],
        _output: &mut [Complex<Self>; N],
    ) -> bool {
        false
    }

    /// Real parts stored contiguously for vector twiddle loads.
    const ROOT_RE: [Self; N] = {
        let mut values = [Self::VALUES[0].re; N];
        let mut i = 0;
        while i < N {
            values[i] = Self::VALUES[i].re;
            i += 1;
        }
        values
    };

    /// Imaginary parts stored contiguously for vector twiddle loads.
    const ROOT_IM: [Self; N] = {
        let mut values = [Self::VALUES[0].im; N];
        let mut i = 0;
        while i < N {
            values[i] = Self::VALUES[i].im;
            i += 1;
        }
        values
    };
}

// Stable Rust cannot use { N - 1 } as a const argument. Resolve the
// function pointer *inside* const evaluation so even debug builds only
// instantiate the selected convolution, not every arm of a runtime match.
macro_rules! rader_kernel {
    ($($slot:literal),*) => {
        const {
            type Kernel<T, const P: usize> = fn(&[Complex<T>; P], &mut [Complex<T>; P]);
            match RADER_PLANS.slot[N] {
                $($slot => Some(Rader::<N, INVERSE>::convolve::<Self, { RADER_PLANS.inner[$slot] }> as Kernel<Self, N>),)*
                _ => None,
            }
        }
    };
}

macro_rules! impl_fft_roots {
    ($scalar:ty, $narrow:ident) => {
        impl<const N: usize> FftRoots<N> for $scalar {
            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            #[inline(always)]
            fn try_tiles<const INVERSE: bool, const H: usize, const C: usize>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) -> bool {
                use interleaved::native::tiled::{tile_width, transform};
                let Some(width) =
                    (const { tile_width(H, C, <Self::Simd as SimdBackend<Self>>::LANES) })
                else {
                    return false;
                };
                #[cfg(all(
                    target_arch = "x86_64",
                    target_feature = "avx",
                    not(feature = "simd-audit-sse2")
                ))]
                if width < <Self::Simd as SimdBackend<Self>>::LANES {
                    transform::<
                        Self,
                        sse_backend::$narrow,
                        N,
                        INVERSE,
                        H,
                        C,
                        { <sse_backend::$narrow as SimdBackend<Self>>::LANES },
                    >(input, output);
                    return true;
                }
                debug_assert_eq!(width, <Self::Simd as SimdBackend<Self>>::LANES);
                transform::<
                    Self,
                    Self::Simd,
                    N,
                    INVERSE,
                    H,
                    C,
                    { <Self::Simd as SimdBackend<Self>>::LANES },
                >(input, output);
                true
            }

            #[inline(always)]
            fn try_interleaved_rader<const INVERSE: bool>(
                input: &[Complex<Self>; N],
                output: &mut [Complex<Self>; N],
            ) -> bool {
                let Some(run) = rader_kernel!(
                    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21,
                    22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39
                ) else {
                    return false;
                };
                run(input, output);
                true
            }

            const VALUES: [Complex<$scalar>; N] = {
                let mut values = [Complex::new(0.0 as $scalar, 0.0 as $scalar); N];
                let mut i = 0;
                while i < N {
                    let root = Roots::<N>::VALUES[i];
                    values[i] = Complex::new(root.re as $scalar, root.im as $scalar);
                    i += 1;
                }
                values
            };
        }
    };
}

impl_fft_roots!(f32, F32);
impl_fft_roots!(f64, F64);

#[inline(always)]
fn from_f64_internal<T: FftScalar>(v: f64) -> T {
    T::from_f64(v)
}

#[inline(always)]
fn scalar_twiddle<const N: usize, const INVERSE: bool, T: FftRoots<N>>(power: usize) -> Complex<T> {
    let index = power % N;
    Complex::new(
        <T as FftRoots<N>>::ROOT_RE[index],
        if INVERSE {
            <T as FftRoots<N>>::ROOT_IM[index]
        } else {
            -<T as FftRoots<N>>::ROOT_IM[index]
        },
    )
}

// Roots are computed at compile time. The direction only changes their sign.
struct Roots<const N: usize>;

impl<const N: usize> Roots<N> {
    const VALUES: [Complex<f64>; N] = {
        const { assert!(N >= 1, "FFT root table requires N >= 1") };
        let mut roots = [Complex::new(0.0, 0.0); N];
        let mut i = 0;
        while i < N {
            let angle = core::f64::consts::TAU * i as f64 / N as f64;
            roots[i] = Complex::new(trig_const::cos(angle), trig_const::sin(angle));
            i += 1;
        }
        roots
    };
}

const fn bluestein_len(n: usize) -> usize {
    let target = 2 * n - 1;
    let mut len = 1;
    while len < target {
        len *= 2;
    }
    len
}

const fn prefer_bluestein(n: usize) -> bool {
    // Direct butterflies beat Bluestein for supported sizes in the scalar,
    // NEON, and SSE2 measurements. Keep the heuristic for future planner work;
    // the public API currently restricts transforms to MAX_LEN.
    if n <= MAX_LEN {
        return false;
    }
    let conv_len = bluestein_len(n);
    let mut log2_len = 0;
    let mut len = 1;
    while len < conv_len {
        len *= 2;
        log2_len += 1;
    }
    n * n > 5 * conv_len * log2_len
}

// Large prime transforms use a convolution of the next power-of-two length.
// The buffers have fixed capacity; the active length and all chirp/kernel data
// are specialized for N.
struct Bluestein<const N: usize, const INVERSE: bool>;

impl<const N: usize, const INVERSE: bool> Bluestein<N, INVERSE> {
    const CONV_LEN: usize = bluestein_len(N);

    const CHIRP: [Complex<f64>; MAX_LEN] = {
        let mut values = [Complex::new(0.0, 0.0); MAX_LEN];
        let mut i = 0;
        while i < N {
            let phase = (i * i) % (2 * N);
            let angle = core::f64::consts::PI * phase as f64 / N as f64;
            let sign = if INVERSE { 1.0 } else { -1.0 };
            values[i] = Complex::new(trig_const::cos(angle), sign * trig_const::sin(angle));
            i += 1;
        }
        values
    };

    const ROOTS: [Complex<f64>; MAX_CONV_LEN / 2] = {
        let mut values = [Complex::new(0.0, 0.0); MAX_CONV_LEN / 2];
        let mut i = 0;
        while i < Self::CONV_LEN / 2 {
            let angle = core::f64::consts::TAU * i as f64 / Self::CONV_LEN as f64;
            values[i] = Complex::new(trig_const::cos(angle), -trig_const::sin(angle));
            i += 1;
        }
        values
    };

    const KERNEL_FFT: [Complex<f64>; MAX_CONV_LEN] = {
        let mut values = [Complex::new(0.0, 0.0); MAX_CONV_LEN];
        let mut i = 0;
        while i < N {
            let chirp = Self::CHIRP[i];
            let kernel = Complex::new(chirp.re, -chirp.im);
            values[i] = kernel;
            if i != 0 {
                values[Self::CONV_LEN - i] = kernel;
            }
            i += 1;
        }

        let mut i = 1;
        let mut j = 0;
        while i < Self::CONV_LEN {
            let mut bit = Self::CONV_LEN >> 1;
            while j & bit != 0 {
                j ^= bit;
                bit >>= 1;
            }
            j ^= bit;
            if i < j {
                values.swap(i, j);
            }
            i += 1;
        }

        let mut len = 2;
        while len <= Self::CONV_LEN {
            let half = len / 2;
            let mut base = 0;
            while base < Self::CONV_LEN {
                let mut q = 0;
                while q < half {
                    let angle = core::f64::consts::TAU * q as f64 / len as f64;
                    let wr = trig_const::cos(angle);
                    let wi = -trig_const::sin(angle);
                    let a = values[base + q];
                    let b = values[base + q + half];
                    let tr = b.re * wr - b.im * wi;
                    let ti = b.re * wi + b.im * wr;
                    values[base + q] = Complex::new(a.re + tr, a.im + ti);
                    values[base + q + half] = Complex::new(a.re - tr, a.im - ti);
                    q += 1;
                }
                base += len;
            }
            len *= 2;
        }
        values
    };

    #[inline]
    fn split<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        let zero = T::zero();
        let mut re = [zero; MAX_CONV_LEN];
        let mut im = [zero; MAX_CONV_LEN];
        let mut i = 0;
        while i < N {
            let chirp = Self::CHIRP[i];
            let wr = from_f64_internal::<T>(chirp.re);
            let wi = from_f64_internal::<T>(chirp.im);
            re[i] = input.re[i].mul_add(wr, -input.im[i] * wi);
            im[i] = input.im[i].mul_add(wr, input.re[i] * wi);
            i += 1;
        }

        Self::fft_work::<T, T::Simd, false>(&mut re, &mut im);
        i = 0;
        while i < Self::CONV_LEN {
            let kernel = Self::KERNEL_FFT[i];
            let wr = from_f64_internal::<T>(kernel.re);
            let wi = from_f64_internal::<T>(kernel.im);
            let ar = re[i];
            let ai = im[i];
            re[i] = ar.mul_add(wr, -ai * wi);
            im[i] = ai.mul_add(wr, ar * wi);
            i += 1;
        }
        Self::fft_work::<T, T::Simd, true>(&mut re, &mut im);

        let scale = T::one() / from_f64_internal::<T>(Self::CONV_LEN as f64);
        let mut output = Split {
            re: [zero; N],
            im: [zero; N],
        };
        i = 0;
        while i < N {
            let chirp = Self::CHIRP[i];
            let wr = from_f64_internal::<T>(chirp.re);
            let wi = from_f64_internal::<T>(chirp.im);
            let ar = re[i] * scale;
            let ai = im[i] * scale;
            output.re[i] = ar.mul_add(wr, -ai * wi);
            output.im[i] = ai.mul_add(wr, ar * wi);
            i += 1;
        }
        output
    }

    #[inline]
    fn fft_work<T: FftScalar, B: SimdBackend<T>, const DIR_INVERSE: bool>(
        re: &mut [T; MAX_CONV_LEN],
        im: &mut [T; MAX_CONV_LEN],
    ) {
        let len = Self::CONV_LEN;
        let mut i = 1;
        let mut j = 0;
        while i < len {
            let mut bit = len >> 1;
            while j & bit != 0 {
                j ^= bit;
                bit >>= 1;
            }
            j ^= bit;
            if i < j {
                re.swap(i, j);
                im.swap(i, j);
            }
            i += 1;
        }

        let lanes = B::LANES;
        let zero = B::splat(T::zero());
        let mut stage_len = 2;
        while stage_len <= len {
            let half = stage_len / 2;
            let root_scale = len / stage_len;
            let mut base = 0;
            while base < len {
                let mut q = 0;
                while q + lanes <= half {
                    let mut tw_re = [T::zero(); MAX_SIMD_LANES];
                    let mut tw_im = [T::zero(); MAX_SIMD_LANES];
                    let mut lane = 0;
                    while lane < lanes {
                        let root = Self::ROOTS[(q + lane) * root_scale];
                        tw_re[lane] = from_f64_internal::<T>(root.re);
                        tw_im[lane] = from_f64_internal::<T>(root.im);
                        lane += 1;
                    }
                    // SAFETY: the loop initialized every active lane.
                    let (wr, raw_wi) =
                        unsafe { (B::load(tw_re.as_ptr()), B::load(tw_im.as_ptr())) };
                    let wi = if DIR_INVERSE {
                        B::sub(zero, raw_wi)
                    } else {
                        raw_wi
                    };
                    let a = base + q;
                    let b = a + half;
                    // SAFETY: q + lanes <= half keeps both rows in this stage.
                    unsafe {
                        let ar = B::load(re.as_ptr().add(a));
                        let ai = B::load(im.as_ptr().add(a));
                        let br = B::load(re.as_ptr().add(b));
                        let bi = B::load(im.as_ptr().add(b));
                        let tr = B::mul_add(br, wr, B::mul(bi, B::sub(zero, wi)));
                        let ti = B::mul_add(bi, wr, B::mul(br, wi));
                        B::store(re.as_mut_ptr().add(a), B::add(ar, tr));
                        B::store(im.as_mut_ptr().add(a), B::add(ai, ti));
                        B::store(re.as_mut_ptr().add(b), B::sub(ar, tr));
                        B::store(im.as_mut_ptr().add(b), B::sub(ai, ti));
                    }
                    q += lanes;
                }
                while q < half {
                    let root = Self::ROOTS[q * root_scale];
                    let wr = from_f64_internal::<T>(root.re);
                    let raw_wi = from_f64_internal::<T>(root.im);
                    let wi = if DIR_INVERSE { -raw_wi } else { raw_wi };
                    let a = base + q;
                    let b = a + half;
                    let tr = re[b].mul_add(wr, -im[b] * wi);
                    let ti = im[b].mul_add(wr, re[b] * wi);
                    let ar = re[a];
                    let ai = im[a];
                    re[a] = ar + tr;
                    im[a] = ai + ti;
                    re[b] = ar - tr;
                    im[b] = ai - ti;
                    q += 1;
                }
                base += stage_len;
            }
            stage_len *= 2;
        }
    }
}

// Cooley-Tukey plan: factorization parameters and twiddles are compile-time
// data; the associated kernels operate directly from that plan.
#[derive(Copy, Clone)]
struct Split<T: Copy, const N: usize> {
    re: [T; N],
    im: [T; N],
}

/// Work storage for Cooley-Tukey stages. A stage writes every element in its
/// output range before a later stage reads that range, so scratch arrays do
/// not need to be initialized up front.
struct CooleyBuffer<T: Copy, const N: usize> {
    re: [MaybeUninit<T>; N],
    im: [MaybeUninit<T>; N],
}

impl<T: Copy, const N: usize> CooleyBuffer<T, N> {
    #[inline(always)]
    fn uninit() -> Self {
        Self {
            re: [const { MaybeUninit::uninit() }; N],
            im: [const { MaybeUninit::uninit() }; N],
        }
    }

    #[inline(always)]
    fn from_split(input: Split<T, N>) -> Self {
        let Split { re, im } = input;
        Self {
            // SAFETY: `MaybeUninit<T>` has the same layout as `T`; moving
            // initialized arrays into the scratch representation preserves
            // every element without copying.
            re: unsafe { core::ptr::read((&re as *const [T; N]).cast::<[MaybeUninit<T>; N]>()) },
            // SAFETY: Same layout guarantee as the real component array.
            im: unsafe { core::ptr::read((&im as *const [T; N]).cast::<[MaybeUninit<T>; N]>()) },
        }
    }

    #[inline(always)]
    fn read_re(&self, index: usize) -> T {
        // SAFETY: Cooley stages only read indices inside ranges previously
        // written by a base stage or by a completed child stage.
        unsafe { self.re[index].assume_init_read() }
    }

    #[inline(always)]
    fn read_im(&self, index: usize) -> T {
        // SAFETY: Cooley stages only read indices inside ranges previously
        // written by a base stage or by a completed child stage.
        unsafe { self.im[index].assume_init_read() }
    }

    #[inline(always)]
    fn write_re(&mut self, index: usize, value: T) {
        self.re[index].write(value);
    }

    #[inline(always)]
    fn write_im(&mut self, index: usize, value: T) {
        self.im[index].write(value);
    }

    #[inline(always)]
    fn into_split(self) -> Split<T, N> {
        let CooleyBuffer { re, im } = self;
        Split {
            // SAFETY: The top-level Cooley stage fills every output element
            // before returning, and MaybeUninit<T> has the same layout as T.
            re: unsafe { core::ptr::read((&re as *const [MaybeUninit<T>; N]).cast::<[T; N]>()) },
            // SAFETY: Same initialization and layout guarantees as above.
            im: unsafe { core::ptr::read((&im as *const [MaybeUninit<T>; N]).cast::<[T; N]>()) },
        }
    }
}

impl<T: Float + Copy, const N: usize> Split<T, N> {
    #[inline(always)]
    fn from_complex(input: &[Complex<T>; N]) -> Self {
        let mut re = [T::zero(); N];
        let mut im = [T::zero(); N];
        let mut i = 0;
        while i < N {
            re[i] = input[i].re;
            im[i] = input[i].im;
            i += 1;
        }
        Self { re, im }
    }

    #[inline(always)]
    fn write_complex(self, out: &mut [Complex<T>; N]) {
        let mut i = 0;
        while i < N {
            out[i] = Complex::new(self.re[i], self.im[i]);
            i += 1;
        }
    }
}

#[derive(Copy, Clone)]
struct Factorization {
    factors: [usize; MAX_FACTORS],
    len: usize,
}

const fn factorize(mut n: usize) -> Factorization {
    let mut factors = [0; MAX_FACTORS];
    let mut len = 0;
    while n > 1 {
        let factor = smallest_factor(n);
        factors[len] = factor;
        len += 1;
        n /= factor;
    }
    Factorization { factors, len }
}

const fn has_radix3_square(n: usize) -> bool {
    let factors = factorize(n);
    factors.len == 2 && factors.factors[0] == 3 && factors.factors[1] == 3
}

const fn has_radix9_square(n: usize) -> bool {
    let factors = factorize(n);
    factors.len == 4
        && factors.factors[0] == 3
        && factors.factors[1] == 3
        && factors.factors[2] == 3
        && factors.factors[3] == 3
}

const fn has_radix3_power_of_two(n: usize) -> bool {
    if n < 6 || !n.is_multiple_of(3) {
        return false;
    }
    let m = n / 3;
    m & (m - 1) == 0
}

// Across the measured backends, the generic mixed-radix path wins for the
// larger members of this family; the specialized path remains useful below it.
const MIN_GENERIC_RADIX3_POWER_OF_TWO: usize = 96;

const fn radix_sum(plan: Factorization) -> usize {
    let mut sum = 0;
    let mut i = 0;
    while i < plan.len {
        sum += plan.factors[i];
        i += 1;
    }
    sum
}

const fn prefer_direct_odd<const N: usize>() -> bool {
    let plan = factorize(N);
    // Account for the fixed recursive and scratch-buffer overhead in the
    // mixed-radix path when comparing it with the direct symmetric kernel.
    N * N <= N * radix_sum(plan) + 32 * plan.len
}

// Only non-recursive kernels can serve as inner FFTs. Keep availability
// separate from the cost model that selects Rader for the outer prime.
enum RaderInner {
    Interleaved,
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    Packed,
}

const fn rader_inner(m: usize) -> Option<RaderInner> {
    if interleaved::supports(m) {
        return Some(RaderInner::Interleaved);
    }
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if interleaved::composite::supports_four(m) {
        return Some(RaderInner::Packed);
    }
    None
}

// There are 40 primes in 17..=200. Reserve a slot for each so extending
// the butterfly catalog never requires adding a dispatch case.
struct RaderPlans {
    slot: [usize; MAX_LEN + 1],
    inner: [usize; 40],
}

const RADER_PLANS: RaderPlans = {
    let mut plans = RaderPlans {
        slot: [usize::MAX; MAX_LEN + 1],
        inner: [0; 40],
    };
    let mut count = 0;
    let mut n = 17;
    while n <= MAX_LEN {
        if is_prime(n) && rader_inner(n - 1).is_some() {
            plans.slot[n] = count;
            plans.inner[count] = n - 1;
            count += 1;
        }
        n += 2;
    }
    plans
};

const fn prefer_interleaved_rader<T: FftScalar>(n: usize, lanes: usize) -> bool {
    if !matches!(lanes, 2 | 4 | 8) || RADER_PLANS.slot[n] == usize::MAX {
        return false;
    }
    // Four packed prime transforms improved both directions consistently
    // for f64. Keep f32 on the direct butterfly.
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if matches!(rader_inner(n - 1), Some(RaderInner::Packed)) {
        return T::PREFER_LARGE_RADER;
    }
    // The direct odd kernel pairs symmetric
    // samples. Rader pays for two FFTs and a pointwise product.
    let m = n - 1;
    m / 2 > 2 * radix_sum(factorize(m)) + 1
}

// The generic inner FFT handles small-radix factors up to 11.
const fn supports_rader(n: usize) -> bool {
    if n < 17 || !is_prime(n) {
        return false;
    }
    let mut inner = n - 1;
    while inner > 1 {
        let factor = smallest_factor(inner);
        if factor > 11 {
            return false;
        }
        inner /= factor;
    }
    true
}

#[derive(Copy, Clone)]
enum Algorithm {
    Identity,
    Radix2,
    Rader,
    Bluestein,
    Radix3Square,
    Radix9Square,
    Radix3PowerOfTwo,
    Interleaved,
    OddButterfly,
    Composite,
}

// The size is decomposed once as const data. The selected branch and each
// factor slot are then specialized independently for every `N`.
struct FftPlan<const N: usize, const INVERSE: bool>;

impl<const N: usize, const INVERSE: bool> FftPlan<N, INVERSE> {
    // Standalone odd transforms only. Swapping each non-DC input pair
    // lets the inverse reuse the forward arithmetic and output order.
    const fn swap_inverse_pairs<T: FftScalar>() -> bool {
        if !INVERSE || cfg!(feature = "planner-audit-legacy-inverse") {
            return false;
        }
        let single = core::mem::size_of::<T>() == core::mem::size_of::<f32>();
        if cfg!(target_arch = "x86_64") {
            matches!(N, 9 | 11) || (single && N == 13) || (!single && N == 3)
        } else if cfg!(all(
            target_arch = "aarch64",
            any(target_os = "macos", target_os = "linux")
        )) {
            N == 9 || (single && matches!(N, 3 | 5 | 7))
        } else {
            false
        }
    }

    const fn direct_row<T: FftScalar>() -> bool {
        // The direct f64 row was consistently faster for inverse 5 and 7.
        // Forward 7 was also faster on Linux ARM, but varied across x86 CPUs.
        let x86 = cfg!(target_arch = "x86_64");
        let arm = cfg!(all(target_arch = "aarch64", target_os = "linux"));
        let apple = cfg!(all(target_arch = "aarch64", target_os = "macos"));
        let measured = (INVERSE && (x86 || arm)) || (N == 7 && arm);
        // Without hardware FMA, the scalar odd butterfly calls fma/fmaf
        // inside its accumulation loop. The shared rows avoid those calls.
        let unfused_x86 = x86 && !cfg!(target_feature = "fma");
        N == 6
            || (unfused_x86 && matches!(N, 9 | 11))
            || (N == 5 && x86 && T::PREFER_DIRECT_FIVE)
            || (matches!(N, 5 | 7)
                && T::PREFER_DIRECT_ODD_F64
                && !cfg!(feature = "planner-audit-legacy-small")
                && (measured || apple))
    }

    const ALGORITHM: Algorithm = if N == 1 {
        Algorithm::Identity
    } else if N.is_power_of_two() {
        Algorithm::Radix2
    } else if N % 2 == 1 && is_prime(N) && prefer_bluestein(N) {
        Algorithm::Bluestein
    } else if has_radix3_square(N) && !prefer_direct_odd::<N>() {
        Algorithm::Radix3Square
    } else if has_radix9_square(N) {
        Algorithm::Radix9Square
    } else if has_radix3_power_of_two(N) && N < MIN_GENERIC_RADIX3_POWER_OF_TWO {
        Algorithm::Radix3PowerOfTwo
    } else if N % 2 == 1 && (is_prime(N) || prefer_direct_odd::<N>()) {
        Algorithm::OddButterfly
    } else {
        Algorithm::Composite
    };

    // The tested scalar, NEON, and SSE2 backends favored Rader for this large
    // f64 family; smaller lengths and f32 did not consistently benefit.
    const fn measured_rader<T: FftScalar>() -> bool {
        T::PREFER_LARGE_RADER && N >= 160 && supports_rader(N)
    }

    const fn algorithm<T: FftScalar>() -> Algorithm {
        if matches!(T::Simd::LANES, 2 | 4 | 8) && interleaved::supports(N) {
            return Algorithm::Interleaved;
        }
        if Self::measured_rader::<T>() {
            Algorithm::Rader
        } else {
            Self::ALGORITHM
        }
    }

    #[inline(always)]
    fn apply<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        match const { Self::algorithm::<T>() } {
            Algorithm::Interleaved => unreachable!("interleaved input handled by transform"),
            Algorithm::Identity => input,
            Algorithm::Radix2 => Radix2Butterfly::<N, INVERSE>::split(input),
            Algorithm::Rader => Rader::<N, INVERSE>::split(input),
            Algorithm::Bluestein => Bluestein::<N, INVERSE>::split(input),
            Algorithm::Radix3Square => Radix3Square::<N, INVERSE>::split(input),
            Algorithm::Radix9Square => Radix9Square::<T, N, INVERSE>::split(input),
            Algorithm::Radix3PowerOfTwo => Radix3PowerOfTwo::<N, INVERSE>::split(input),
            Algorithm::OddButterfly => OddButterfly::<N>::split::<INVERSE, T>(input),
            Algorithm::Composite => CooleyTukey::<N, INVERSE>::split(input),
        }
    }

    // On AArch64, keeping the two FFTs out of the convolution improves
    // throughput without changing how standalone transforms are inlined.
    #[cfg_attr(
        any(target_arch = "aarch64", feature = "planner-audit-outline"),
        inline(never)
    )]
    #[cfg_attr(
        not(any(target_arch = "aarch64", feature = "planner-audit-outline")),
        inline(always)
    )]
    fn apply_rader_inner<T: FftRoots<N>>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
        match const { rader_inner(N) } {
            Some(RaderInner::Interleaved) => {
                interleaved::apply::<T, N, INVERSE, true>(input, output)
            }
            #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
            Some(RaderInner::Packed) => {
                let run = const { interleaved::composite::kernel::<T, N, INVERSE>() }
                    .expect("packed Rader inner");
                run(input, output);
            }
            None => unreachable!("unsupported Rader inner length"),
        }
    }

    fn apply_complex<T: FftRoots<N>>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
        #[cfg(target_arch = "x86_64")]
        if const { twice_prime(N) } {
            return good_thomas_pair::<T, N, INVERSE>(input, output);
        }
        #[cfg(target_arch = "x86_64")]
        if let Some(run) = const {
            if matches!(Self::algorithm::<T>(), Algorithm::Composite) {
                interleaved::composite::kernel::<T, N, INVERSE>()
            } else {
                None
            }
        } {
            return run(input, output);
        }
        match const { Self::algorithm::<T>() } {
            Algorithm::OddButterfly if N > 15 => {
                PrimeButterfly::<T, N, INVERSE, MAX_FACTORS>::split(Split::from_complex(input))
                    .write_complex(output)
            }
            Algorithm::OddButterfly if const { Self::swap_inverse_pairs::<T>() } => {
                if N / 2 > 2 {
                    OddButterfly::<N, true>::split_complex::<false, T>(input, output)
                } else {
                    OddButterfly::<N, true>::split_unrolled::<false, T>(Split::from_complex(input))
                        .write_complex(output)
                }
            }
            Algorithm::OddButterfly if N / 2 > 2 => {
                OddButterfly::<N>::split_complex::<INVERSE, T>(input, output)
            }
            _ => Self::apply(Split::from_complex(input)).write_complex(output),
        }
    }
}

#[cfg(any(test, target_arch = "x86_64"))]
const fn twice_prime(n: usize) -> bool {
    n.is_multiple_of(2) && n / 2 > 31 && is_prime(n / 2)
}

// For N = 2p, index the input by (2j + pa) mod N. The two radix-2
// outputs feed independent p-point transforms. Bin k then reads the
// branch k mod 2 at frequency k mod p, with no inter-stage twiddles.
#[cfg(any(test, target_arch = "x86_64"))]
fn good_thomas_pair<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    assert!(twice_prime(N));
    let p = N / 2;
    let mut buffer = CooleyBuffer::<T, N>::uninit();
    // Initialize both complete halves before the in-place butterflies.
    for j in 0..p {
        let a = input[2 * j];
        let b = input[(2 * j + p) % N];
        buffer.write_re(j, a.re + b.re);
        buffer.write_im(j, a.im + b.im);
        buffer.write_re(j + p, a.re - b.re);
        buffer.write_im(j + p, a.im - b.im);
    }
    // Factorization of 2p puts p at depth one.
    for start in [0, p] {
        PrimeButterfly::<T, N, INVERSE, 1>::combine_in_place::<T::Simd>(&mut buffer, start, p);
    }
    for j in 0..p {
        let sum = Complex::new(buffer.read_re(j), buffer.read_im(j));
        let diff = Complex::new(buffer.read_re(j + p), buffer.read_im(j + p));
        // Adding the odd prime flips parity.
        (output[j], output[j + p]) = if j % 2 == 0 { (sum, diff) } else { (diff, sum) };
    }
}

#[test]
fn good_thomas_pair_preserves_bin_order() {
    assert!(!twice_prime(62));
    assert!(!twice_prime(98));
    assert!(!twice_prime(111));
    fn check<const N: usize, const INVERSE: bool>()
    where
        f64: FftRoots<N>,
    {
        let input = core::array::from_fn(|j| Complex::new((j % 11) as f64, (j % 7) as f64));
        let mut actual = [Complex::new(0.0, 0.0); N];
        good_thomas_pair::<f64, N, INVERSE>(&input, &mut actual);
        let expected = CooleyTukey::<N, INVERSE>::split(Split::from_complex(&input));
        for (k, value) in actual.iter().enumerate() {
            assert!((value.re - expected.re[k]).abs() < 1e-9, "real bin {k}");
            assert!(
                (value.im - expected.im[k]).abs() < 1e-9,
                "imaginary bin {k}"
            );
        }
    }
    check::<74, false>();
    check::<194, true>();
}

// Rader reduces a prime-length transform to a cyclic convolution of length N-1.
// The inner transform uses fixed N-element storage because stable Rust cannot
// express N-1 as a generic array length or FFT type.
struct Rader<const N: usize, const INVERSE: bool>;

impl<const N: usize, const INVERSE: bool> Rader<N, INVERSE> {
    const ACTIVE: bool = RADER_PLANS.slot[N] != usize::MAX || (N >= 160 && supports_rader(N));
    const LEN: usize = if N > 1 { N - 1 } else { 1 };

    const GENERATOR: usize = {
        let mut generator = 2;
        let mut found = 0;
        while Self::ACTIVE && generator < N {
            let mut power = 1;
            let mut order = 0;
            loop {
                power = power * generator % N;
                order += 1;
                if power == 1 || order >= N {
                    break;
                }
            }
            if order == N - 1 {
                found = generator;
                break;
            }
            generator += 1;
        }
        found
    };

    const POWERS: [usize; N] = {
        let mut values = [0; N];
        let mut value = 1;
        let mut i = 0;
        while Self::ACTIVE && i < Self::LEN {
            values[i] = value;
            value = value * Self::GENERATOR % N;
            i += 1;
        }
        values
    };

    const INNER_ROOTS: [Complex<f64>; N] = {
        let mut roots = [Complex::new(0.0, 0.0); N];
        let mut i = 0;
        while Self::ACTIVE && i < Self::LEN {
            let angle = core::f64::consts::TAU * i as f64 / (N - 1) as f64;
            roots[i] = Complex::new(trig_const::cos(angle), trig_const::sin(angle));
            i += 1;
        }
        roots
    };

    // The convolution kernel is independent of the input. Compute its DFT
    // once at compile time; only N-1 coefficients are active.
    const KERNEL_FFT: [Complex<f64>; N] = {
        let mut spectrum = [Complex::new(0.0, 0.0); N];
        let mut k = 0;
        while Self::ACTIVE && k < Self::LEN {
            let mut re = 0.0;
            let mut im = 0.0;
            let mut t = 0;
            while t < N - 1 {
                let exponent = Self::POWERS[(Self::LEN - t) % Self::LEN];
                let outer = Roots::<N>::VALUES[exponent];
                let wi = if INVERSE { outer.im } else { -outer.im };
                let inner = Self::INNER_ROOTS[(k * t) % Self::LEN];
                re += outer.re * inner.re + wi * inner.im;
                im += wi * inner.re - outer.re * inner.im;
                t += 1;
            }
            spectrum[k] = Complex::new(re, im);
            k += 1;
        }
        spectrum
    };

    // Fold normalization into
    // the fixed spectrum so the final permutation only adds the DC offset.
    fn convolve<T: FftRoots<M>, const M: usize>(
        input: &[Complex<T>; N],
        output: &mut [Complex<T>; N],
    ) {
        assert_eq!(M + 1, N);
        let mut values = core::array::from_fn(|i| input[Self::POWERS[i]]);
        let mut spectrum = [Complex::new(T::zero(), T::zero()); M];
        FftPlan::<M, false>::apply_rader_inner::<T>(&values, &mut spectrum);
        // The inner DC bin already sums every sample except input[0].
        output[0] = input[0] + spectrum[0];
        let kernel = const {
            let mut k = Self::KERNEL_FFT;
            let mut i = 0;
            while i < Self::LEN {
                k[i].re /= Self::LEN as f64;
                k[i].im /= Self::LEN as f64;
                i += 1;
            }
            k
        };
        if let Some(run) = const { interleaved::fused::select::<T, M>() } {
            if cfg!(feature = "planner-audit-grouped") {
                interleaved::multiply_spectrum(&mut spectrum, &kernel[..M]);
            }
            run(&spectrum, &mut values, &kernel[..M]);
        } else {
            interleaved::multiply_spectrum(&mut spectrum, &kernel[..M]);
            FftPlan::<M, true>::apply_rader_inner::<T>(&spectrum, &mut values);
        }
        output[1] = input[0] + values[0];
        for i in 1..M {
            output[Self::POWERS[M - i]] = input[0] + values[i];
        }
    }

    #[inline]
    fn split<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        let zero = T::zero();
        let mut values = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut scratch = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut roots_re = [zero; N];
        let mut roots_im = [zero; N];
        let mut dc_re = input.re[0];
        let mut dc_im = input.im[0];
        let mut i = 0;
        while i < N - 1 {
            let index = Self::POWERS[i];
            values.re[i] = input.re[index];
            values.im[i] = input.im[index];
            dc_re = dc_re + values.re[i];
            dc_im = dc_im + values.im[i];
            roots_re[i] = from_f64_internal::<T>(Self::INNER_ROOTS[i].re);
            roots_im[i] = from_f64_internal::<T>(Self::INNER_ROOTS[i].im);
            i += 1;
        }
        Self::inner_fft::<T, T::Simd, false>(&values, &mut scratch, &roots_re, &roots_im);
        i = 0;
        while i < N - 1 {
            let kernel = Self::KERNEL_FFT[i];
            let wr = from_f64_internal::<T>(kernel.re);
            let wi = from_f64_internal::<T>(kernel.im);
            let ar = scratch.re[i];
            let ai = scratch.im[i];
            scratch.re[i] = ar.mul_add(wr, -ai * wi);
            scratch.im[i] = ai.mul_add(wr, ar * wi);
            i += 1;
        }
        Self::inner_fft::<T, T::Simd, true>(&scratch, &mut values, &roots_re, &roots_im);
        let scale = T::one() / from_f64_internal::<T>((N - 1) as f64);
        let mut output = Split {
            re: [zero; N],
            im: [zero; N],
        };
        output.re[0] = dc_re;
        output.im[0] = dc_im;
        i = 0;
        while i < N - 1 {
            let index = Self::POWERS[(Self::LEN - i) % Self::LEN];
            output.re[index] = input.re[0] + values.re[i] * scale;
            output.im[index] = input.im[0] + values.im[i] * scale;
            i += 1;
        }
        output
    }

    const PERMUTATION: [usize; N] = {
        let mut permutation = [0; N];
        if Self::ACTIVE {
            let mut index = 0;
            while index < Self::LEN {
                let mut remaining = index;
                let mut length = Self::LEN;
                let mut stride = 1;
                let mut input_index = 0;
                while length > 1 {
                    let radix = smallest_factor(length);
                    length /= radix;
                    let branch = remaining / length;
                    remaining %= length;
                    input_index += branch * stride;
                    stride *= radix;
                }
                permutation[index] = input_index;
                index += 1;
            }
        }
        permutation
    };

    #[inline(never)]
    fn inner_fft<T: FftRoots<N>, B: SimdBackend<T>, const BACKWARD: bool>(
        input: &Split<T, N>,
        output: &mut Split<T, N>,
        roots_re: &[T; N],
        roots_im: &[T; N],
    ) {
        let mut i = 0;
        while i < Self::LEN {
            let source = Self::PERMUTATION[i];
            output.re[i] = input.re[source];
            output.im[i] = input.im[source];
            i += 1;
        }
        let mut factors = [0; MAX_FACTORS];
        let mut count = 0;
        let mut rest = Self::LEN;
        while rest > 1 {
            let radix = smallest_factor(rest);
            factors[count] = radix;
            count += 1;
            rest /= radix;
        }
        const { assert!(B::LANES > 0 && B::LANES <= MAX_SIMD_LANES) };
        let mut w1_re = [T::zero(); N];
        let mut w1_im = [T::zero(); N];
        let mut w2_re = [T::zero(); N];
        let mut w2_im = [T::zero(); N];
        let mut len = 1;
        while count > 0 {
            count -= 1;
            let radix = factors[count];
            len *= radix;
            let sub = len / radix;
            let root_scale = (N - 1) / len;
            let mut q = 0;
            while q < sub {
                w1_re[q] = roots_re[q * root_scale];
                w1_im[q] = roots_im[q * root_scale];
                if radix == 3 {
                    w2_re[q] = roots_re[2 * q * root_scale];
                    w2_im[q] = roots_im[2 * q * root_scale];
                }
                q += 1;
            }
            let mut base = 0;
            while base < Self::LEN {
                if radix > 3 {
                    // A generic symmetric odd-radix butterfly reduces each
                    // pair of output frequencies together.
                    let half = radix / 2;
                    let mut q = 0;
                    while q < sub {
                        let mut vr = [T::zero(); 11];
                        let mut vi = [T::zero(); 11];
                        let mut j = 0;
                        while j < radix {
                            let index = base + j * sub + q;
                            let xr = output.re[index];
                            let xi = output.im[index];
                            if q == 0 || j == 0 {
                                vr[j] = xr;
                                vi[j] = xi;
                            } else {
                                let exponent = j * q * root_scale;
                                let wr = roots_re[exponent];
                                let wi = if BACKWARD {
                                    roots_im[exponent]
                                } else {
                                    -roots_im[exponent]
                                };
                                vr[j] = xr.mul_add(wr, -xi * wi);
                                vi[j] = xi.mul_add(wr, xr * wi);
                            }
                            j += 1;
                        }
                        let mut sums_re = [T::zero(); 5];
                        let mut sums_im = [T::zero(); 5];
                        let mut diffs_re = [T::zero(); 5];
                        let mut diffs_im = [T::zero(); 5];
                        let mut dc_re = vr[0];
                        let mut dc_im = vi[0];
                        j = 0;
                        while j < half {
                            let low = j + 1;
                            let high = radix - low;
                            sums_re[j] = vr[low] + vr[high];
                            sums_im[j] = vi[low] + vi[high];
                            diffs_re[j] = vr[low] - vr[high];
                            diffs_im[j] = vi[low] - vi[high];
                            dc_re = dc_re + sums_re[j];
                            dc_im = dc_im + sums_im[j];
                            j += 1;
                        }
                        output.re[base + q] = dc_re;
                        output.im[base + q] = dc_im;
                        let mut k = 1;
                        while k <= half {
                            let mut even_re = vr[0];
                            let mut even_im = vi[0];
                            let mut odd_re = T::zero();
                            let mut odd_im = T::zero();
                            j = 0;
                            while j < half {
                                let exponent = (k * (j + 1) * (Self::LEN / radix)) % Self::LEN;
                                let wr = roots_re[exponent];
                                let wi = if BACKWARD {
                                    roots_im[exponent]
                                } else {
                                    -roots_im[exponent]
                                };
                                even_re = sums_re[j].mul_add(wr, even_re);
                                even_im = sums_im[j].mul_add(wr, even_im);
                                odd_re = diffs_re[j].mul_add(wi, odd_re);
                                odd_im = diffs_im[j].mul_add(wi, odd_im);
                                j += 1;
                            }
                            let low = base + k * sub + q;
                            let high = base + (radix - k) * sub + q;
                            output.re[low] = even_re - odd_im;
                            output.im[low] = even_im + odd_re;
                            output.re[high] = even_re + odd_im;
                            output.im[high] = even_im - odd_re;
                            k += 1;
                        }
                        q += 1;
                    }
                    base += len;
                    continue;
                }
                let mut q = 0;
                while q + B::LANES <= sub {
                    let a = base + q;
                    let b = a + sub;
                    let zero = B::splat(T::zero());
                    // SAFETY: each batch fits in its stage row and the twiddle arrays.
                    unsafe {
                        let wr = B::load(w1_re.as_ptr().add(q));
                        let raw_wi = B::load(w1_im.as_ptr().add(q));
                        let wi = if BACKWARD {
                            raw_wi
                        } else {
                            B::sub(zero, raw_wi)
                        };
                        let ar = B::load(output.re.as_ptr().add(a));
                        let ai = B::load(output.im.as_ptr().add(a));
                        let br = B::load(output.re.as_ptr().add(b));
                        let bi = B::load(output.im.as_ptr().add(b));
                        let b_re = B::mul_add(br, wr, B::mul(bi, B::sub(zero, wi)));
                        let b_im = B::mul_add(bi, wr, B::mul(br, wi));
                        if radix == 2 {
                            B::store(output.re.as_mut_ptr().add(a), B::add(ar, b_re));
                            B::store(output.im.as_mut_ptr().add(a), B::add(ai, b_im));
                            B::store(output.re.as_mut_ptr().add(b), B::sub(ar, b_re));
                            B::store(output.im.as_mut_ptr().add(b), B::sub(ai, b_im));
                        } else {
                            let c = b + sub;
                            let wr2 = B::load(w2_re.as_ptr().add(q));
                            let raw_wi2 = B::load(w2_im.as_ptr().add(q));
                            let wi2 = if BACKWARD {
                                raw_wi2
                            } else {
                                B::sub(zero, raw_wi2)
                            };
                            let cr = B::load(output.re.as_ptr().add(c));
                            let ci = B::load(output.im.as_ptr().add(c));
                            let c_re = B::mul_add(cr, wr2, B::mul(ci, B::sub(zero, wi2)));
                            let c_im = B::mul_add(ci, wr2, B::mul(cr, wi2));
                            let sum_re = B::add(b_re, c_re);
                            let sum_im = B::add(b_im, c_im);
                            let half = B::splat(T::HALF);
                            let scale = B::splat(T::SQRT3_OVER_2);
                            let base_re = B::sub(ar, B::mul(half, sum_re));
                            let base_im = B::sub(ai, B::mul(half, sum_im));
                            let diff_re = B::mul(scale, B::sub(b_re, c_re));
                            let diff_im = B::mul(scale, B::sub(b_im, c_im));
                            let (rot_re, rot_im) = if BACKWARD {
                                (B::sub(zero, diff_im), diff_re)
                            } else {
                                (diff_im, B::sub(zero, diff_re))
                            };
                            B::store(output.re.as_mut_ptr().add(a), B::add(ar, sum_re));
                            B::store(output.im.as_mut_ptr().add(a), B::add(ai, sum_im));
                            B::store(output.re.as_mut_ptr().add(b), B::add(base_re, rot_re));
                            B::store(output.im.as_mut_ptr().add(b), B::add(base_im, rot_im));
                            B::store(output.re.as_mut_ptr().add(c), B::sub(base_re, rot_re));
                            B::store(output.im.as_mut_ptr().add(c), B::sub(base_im, rot_im));
                        }
                    }
                    q += B::LANES;
                }
                while q < sub {
                    let a = base + q;
                    let b = a + sub;
                    let wr = roots_re[q * root_scale];
                    let wi = if BACKWARD {
                        roots_im[q * root_scale]
                    } else {
                        -roots_im[q * root_scale]
                    };
                    let br = output.re[b];
                    let bi = output.im[b];
                    let b_re = br.mul_add(wr, -bi * wi);
                    let b_im = bi.mul_add(wr, br * wi);
                    let a_re = output.re[a];
                    let a_im = output.im[a];
                    if radix == 2 {
                        output.re[a] = a_re + b_re;
                        output.im[a] = a_im + b_im;
                        output.re[b] = a_re - b_re;
                        output.im[b] = a_im - b_im;
                    } else {
                        let c = b + sub;
                        let wr2 = roots_re[2 * q * root_scale];
                        let wi2 = if BACKWARD {
                            roots_im[2 * q * root_scale]
                        } else {
                            -roots_im[2 * q * root_scale]
                        };
                        let cr = output.re[c];
                        let ci = output.im[c];
                        let c_re = cr.mul_add(wr2, -ci * wi2);
                        let c_im = ci.mul_add(wr2, cr * wi2);
                        let sum_re = b_re + c_re;
                        let sum_im = b_im + c_im;
                        let base_re = a_re - T::HALF * sum_re;
                        let base_im = a_im - T::HALF * sum_im;
                        let diff_re = T::SQRT3_OVER_2 * (b_re - c_re);
                        let diff_im = T::SQRT3_OVER_2 * (b_im - c_im);
                        let (rot_re, rot_im) = if BACKWARD {
                            (-diff_im, diff_re)
                        } else {
                            (diff_im, -diff_re)
                        };
                        output.re[a] = a_re + sum_re;
                        output.im[a] = a_im + sum_im;
                        output.re[b] = base_re + rot_re;
                        output.im[b] = base_im + rot_im;
                        output.re[c] = base_re - rot_re;
                        output.im[c] = base_im - rot_im;
                    }
                    q += 1;
                }
                base += len;
            }
        }
    }
}

struct Radix2Butterfly<const N: usize, const INVERSE: bool>;

// Fixed-capacity, stage-specific twiddles in the order consumed by SIMD lanes.
// The active stage length is const, so the strided root gather is performed
// while evaluating these constants rather than inside every butterfly batch.
struct StageTwiddles<T, const N: usize, const LEN: usize>(core::marker::PhantomData<T>);

impl<T: FftRoots<N>, const N: usize, const LEN: usize> StageTwiddles<T, N, LEN> {
    const TW1_RE: [T; MAX_ODD_HALF] = {
        let mut values = [<T as FftRoots<N>>::ROOT_RE[0]; MAX_ODD_HALF];
        let root_scale = N / LEN;
        let mut q = 0;
        while q < LEN / 2 && q < MAX_ODD_HALF {
            values[q] = <T as FftRoots<N>>::ROOT_RE[(q * root_scale) % N];
            q += 1;
        }
        values
    };

    const TW1_IM: [T; MAX_ODD_HALF] = {
        let mut values = [<T as FftRoots<N>>::ROOT_IM[0]; MAX_ODD_HALF];
        let root_scale = N / LEN;
        let mut q = 0;
        while q < LEN / 2 && q < MAX_ODD_HALF {
            values[q] = <T as FftRoots<N>>::ROOT_IM[(q * root_scale) % N];
            q += 1;
        }
        values
    };

    const TW2_RE: [T; MAX_ODD_HALF] = {
        let mut values = [<T as FftRoots<N>>::ROOT_RE[0]; MAX_ODD_HALF];
        let root_scale = N / LEN;
        let mut q = 0;
        while q < LEN / 4 && q < MAX_ODD_HALF {
            values[q] = <T as FftRoots<N>>::ROOT_RE[(2 * q * root_scale) % N];
            q += 1;
        }
        values
    };

    const TW2_IM: [T; MAX_ODD_HALF] = {
        let mut values = [<T as FftRoots<N>>::ROOT_IM[0]; MAX_ODD_HALF];
        let root_scale = N / LEN;
        let mut q = 0;
        while q < LEN / 4 && q < MAX_ODD_HALF {
            values[q] = <T as FftRoots<N>>::ROOT_IM[(2 * q * root_scale) % N];
            q += 1;
        }
        values
    };

    const TW3_RE: [T; MAX_ODD_HALF] = {
        let mut values = [<T as FftRoots<N>>::ROOT_RE[0]; MAX_ODD_HALF];
        let root_scale = N / LEN;
        let mut q = 0;
        while q < LEN / 4 && q < MAX_ODD_HALF {
            values[q] = <T as FftRoots<N>>::ROOT_RE[(3 * q * root_scale) % N];
            q += 1;
        }
        values
    };

    const TW3_IM: [T; MAX_ODD_HALF] = {
        let mut values = [<T as FftRoots<N>>::ROOT_IM[0]; MAX_ODD_HALF];
        let root_scale = N / LEN;
        let mut q = 0;
        while q < LEN / 4 && q < MAX_ODD_HALF {
            values[q] = <T as FftRoots<N>>::ROOT_IM[(3 * q * root_scale) % N];
            q += 1;
        }
        values
    };
}

macro_rules! radix2_stage {
    ($output:ident, $len:expr) => {
        if N >= $len {
            let mut base = 0;
            while base < N {
                Self::stage::<T, T::Simd, $len>(&mut $output, base);
                base += $len;
            }
        }
    };
}

macro_rules! radix4_butterfly {
    ($output:ident, $base:ident, $len:tt, $j:expr) => {
        if $j < $len / 4 {
            let i0 = $base + $j;
            let i1 = i0 + $len / 4;
            let i2 = i1 + $len / 4;
            let i3 = i2 + $len / 4;
            let root_scale = N / $len;
            let tw1 = scalar_twiddle::<N, INVERSE, T>($j * root_scale);
            let tw2 = scalar_twiddle::<N, INVERSE, T>(2 * $j * root_scale);
            let tw3 = scalar_twiddle::<N, INVERSE, T>(3 * $j * root_scale);

            let x0r = $output.re[i0];
            let x0i = $output.im[i0];
            let x1r = $output.re[i1].mul_add(tw1.re, -$output.im[i1] * tw1.im);
            let x1i = $output.im[i1].mul_add(tw1.re, $output.re[i1] * tw1.im);
            let x2r = $output.re[i2].mul_add(tw2.re, -$output.im[i2] * tw2.im);
            let x2i = $output.im[i2].mul_add(tw2.re, $output.re[i2] * tw2.im);
            let x3r = $output.re[i3].mul_add(tw3.re, -$output.im[i3] * tw3.im);
            let x3i = $output.im[i3].mul_add(tw3.re, $output.re[i3] * tw3.im);

            let e0r = x0r + x2r;
            let e0i = x0i + x2i;
            let e1r = x0r - x2r;
            let e1i = x0i - x2i;
            let s1r = x1r + x3r;
            let s1i = x1i + x3i;
            let d1r = x1r - x3r;
            let d1i = x1i - x3i;
            let (o1r, o1i) = if INVERSE { (-d1i, d1r) } else { (d1i, -d1r) };

            $output.re[i0] = e0r + s1r;
            $output.im[i0] = e0i + s1i;
            $output.re[i1] = e1r + o1r;
            $output.im[i1] = e1i + o1i;
            $output.re[i2] = e0r - s1r;
            $output.im[i2] = e0i - s1i;
            $output.re[i3] = e1r - o1r;
            $output.im[i3] = e1i - o1i;
        }
    };
}

macro_rules! radix4_stage {
    ($output:ident, $len:tt) => {
        if N >= $len {
            let mut base = 0;
            while base < N {
                let lanes = <T as FftScalar>::Simd::LANES;
                let mut q = 0;
                while q + lanes <= $len / 4 {
                    Self::stage4::<T, T::Simd, $len>(&mut $output, base, q);
                    q += lanes;
                }
                #[cfg(all(
                    target_arch = "x86_64",
                    target_feature = "avx",
                    not(feature = "simd-audit-sse2")
                ))]
                if q < $len / 4 {
                    q = Self::stage4_tail::<T, _, $len>(&mut $output, base, q, T::Simd::narrow());
                }
                while q < $len / 4 {
                    radix4_butterfly!($output, base, $len, q);
                    q += 1;
                }
                base += $len;
            }
        }
    };
}

impl<const N: usize, const INVERSE: bool> Radix2Butterfly<N, INVERSE> {
    const BITS: usize = {
        let mut bits = 0;
        while (1usize << bits) < N {
            bits += 1;
        }
        bits
    };

    const DIGIT_REVERSED: [usize; N] = {
        let bits = Self::BITS;
        let mut widths = [0; MAX_FACTORS];
        let mut groups = 0;
        let mut remaining = bits;
        while remaining > 0 {
            if groups < 2 && remaining >= 2 {
                widths[groups] = 2;
                remaining -= 2;
            } else {
                widths[groups] = 1;
                remaining -= 1;
            }
            groups += 1;
        }

        let mut shifts = [0; MAX_FACTORS];
        let mut shift = 0;
        let mut group = 0;
        while group < groups {
            shifts[group] = shift;
            shift += widths[group];
            group += 1;
        }

        let mut indices = [0; N];
        let mut i = 0;
        while i < N {
            let mut reversed = 0;
            let mut destination_shift = 0;
            let mut group = groups;
            while group > 0 {
                group -= 1;
                let width = widths[group];
                let mask = (1 << width) - 1;
                let digit = (i >> shifts[group]) & mask;
                reversed |= digit << destination_shift;
                destination_shift += width;
            }
            indices[i] = reversed;
            i += 1;
        }
        indices
    };

    // Use full vectors first, then a narrower vector if one fits. For
    // example, a 16-point radix-4 stage has just four independent lanes.
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx",
        not(feature = "simd-audit-sse2")
    ))]
    #[inline(always)]
    fn stage4_tail<T: FftRoots<N>, B: SimdBackend<T>, const LEN: usize>(
        output: &mut Split<T, N>,
        base: usize,
        mut q: usize,
        _: core::marker::PhantomData<B>,
    ) -> usize {
        const { assert!(B::LANES > 0) };
        while B::LANES <= LEN / 4 - q {
            Self::stage4::<T, B, LEN>(output, base, q);
            q += B::LANES;
        }
        q
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn stage4<T: FftRoots<N>, B: SimdBackend<T>, const LEN: usize>(
        output: &mut Split<T, N>,
        base: usize,
        q: usize,
    ) {
        let quarter = LEN / 4;
        let zero = B::splat(T::zero());
        // SAFETY: q + lanes <= LEN / 4 and each stage table has at least
        // LEN / 4 initialized entries.
        let (w1r, raw_w1i, w2r, raw_w2i, w3r, raw_w3i) = unsafe {
            (
                B::load(StageTwiddles::<T, N, LEN>::TW1_RE.as_ptr().add(q)),
                B::load(StageTwiddles::<T, N, LEN>::TW1_IM.as_ptr().add(q)),
                B::load(StageTwiddles::<T, N, LEN>::TW2_RE.as_ptr().add(q)),
                B::load(StageTwiddles::<T, N, LEN>::TW2_IM.as_ptr().add(q)),
                B::load(StageTwiddles::<T, N, LEN>::TW3_RE.as_ptr().add(q)),
                B::load(StageTwiddles::<T, N, LEN>::TW3_IM.as_ptr().add(q)),
            )
        };
        let (w1i, w2i, w3i) = if INVERSE {
            (raw_w1i, raw_w2i, raw_w3i)
        } else {
            (
                B::sub(zero, raw_w1i),
                B::sub(zero, raw_w2i),
                B::sub(zero, raw_w3i),
            )
        };

        let re = output.re.as_mut_ptr();
        let im = output.im.as_mut_ptr();
        let i0 = base + q;
        let i1 = i0 + quarter;
        let i2 = i1 + quarter;
        let i3 = i2 + quarter;
        // SAFETY: q + lanes <= quarter keeps all four vectors within the stage.
        unsafe {
            let x0r = B::load(re.add(i0));
            let x0i = B::load(im.add(i0));
            let x1r = B::mul_add(
                B::load(re.add(i1)),
                w1r,
                B::mul(B::load(im.add(i1)), B::sub(zero, w1i)),
            );
            let x1i = B::mul_add(B::load(im.add(i1)), w1r, B::mul(B::load(re.add(i1)), w1i));
            let x2r = B::mul_add(
                B::load(re.add(i2)),
                w2r,
                B::mul(B::load(im.add(i2)), B::sub(zero, w2i)),
            );
            let x2i = B::mul_add(B::load(im.add(i2)), w2r, B::mul(B::load(re.add(i2)), w2i));
            let x3r = B::mul_add(
                B::load(re.add(i3)),
                w3r,
                B::mul(B::load(im.add(i3)), B::sub(zero, w3i)),
            );
            let x3i = B::mul_add(B::load(im.add(i3)), w3r, B::mul(B::load(re.add(i3)), w3i));

            let e0r = B::add(x0r, x2r);
            let e0i = B::add(x0i, x2i);
            let e1r = B::sub(x0r, x2r);
            let e1i = B::sub(x0i, x2i);
            let s1r = B::add(x1r, x3r);
            let s1i = B::add(x1i, x3i);
            let d1r = B::sub(x1r, x3r);
            let d1i = B::sub(x1i, x3i);
            let (o1r, o1i) = if INVERSE {
                (B::sub(zero, d1i), d1r)
            } else {
                (d1i, B::sub(zero, d1r))
            };

            B::store(re.add(i0), B::add(e0r, s1r));
            B::store(im.add(i0), B::add(e0i, s1i));
            B::store(re.add(i1), B::add(e1r, o1r));
            B::store(im.add(i1), B::add(e1i, o1i));
            B::store(re.add(i2), B::sub(e0r, s1r));
            B::store(im.add(i2), B::sub(e0i, s1i));
            B::store(re.add(i3), B::sub(e1r, o1r));
            B::store(im.add(i3), B::sub(e1i, o1i));
        }
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn stage<T: FftRoots<N>, B: SimdBackend<T>, const LEN: usize>(
        output: &mut Split<T, N>,
        base: usize,
    ) {
        let half = LEN / 2;
        let root_scale = N / LEN;
        let lanes = B::LANES;
        let mut j = 0;
        while j + lanes <= half {
            let zero = B::splat(T::zero());
            // SAFETY: j + lanes <= half and the twiddle table initializes
            // LEN / 2 values for this radix-2 stage.
            let (wr, raw_wi) = unsafe {
                (
                    B::load(StageTwiddles::<T, N, LEN>::TW1_RE.as_ptr().add(j)),
                    B::load(StageTwiddles::<T, N, LEN>::TW1_IM.as_ptr().add(j)),
                )
            };
            let wi = if INVERSE {
                raw_wi
            } else {
                B::sub(zero, raw_wi)
            };
            let a = base + j;
            let b = a + half;
            let re = output.re.as_mut_ptr();
            let im = output.im.as_mut_ptr();

            // SAFETY: j + lanes <= half keeps both halves inside this stage's
            // block; both source halves and destination ranges are initialized.
            unsafe {
                let ar = B::load(re.add(a));
                let ai = B::load(im.add(a));
                let br = B::load(re.add(b));
                let bi = B::load(im.add(b));
                let tr = B::mul_add(br, wr, B::mul(bi, B::sub(zero, wi)));
                let ti = B::mul_add(bi, wr, B::mul(br, wi));
                B::store(re.add(a), B::add(ar, tr));
                B::store(im.add(a), B::add(ai, ti));
                B::store(re.add(b), B::sub(ar, tr));
                B::store(im.add(b), B::sub(ai, ti));
            }
            j += lanes;
        }

        while j < half {
            let a = base + j;
            let b = a + half;
            let tw = scalar_twiddle::<N, INVERSE, T>(j * root_scale);
            let tr = output.re[b].mul_add(tw.re, -output.im[b] * tw.im);
            let ti = output.im[b].mul_add(tw.re, output.re[b] * tw.im);
            let ar = output.re[a];
            let ai = output.im[a];
            output.re[a] = ar + tr;
            output.im[a] = ai + ti;
            output.re[b] = ar - tr;
            output.im[b] = ai - ti;
            j += 1;
        }
    }

    #[inline(always)]
    fn split<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        let zero = T::zero();
        let mut output = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut i = 0;
        while i < N {
            let source = Self::DIGIT_REVERSED[i];
            output.re[i] = input.re[source];
            output.im[i] = input.im[source];
            i += 1;
        }

        if Self::BITS == 1 {
            radix2_stage!(output, 2);
        } else if Self::BITS <= 3 {
            // Keep short plans in radix-4 form; deeper plans use radix-2
            // stages to limit the live values in each butterfly.
            radix4_stage!(output, 4);
            if Self::BITS % 2 == 1 {
                radix2_stage!(output, N);
            }
        } else {
            radix4_stage!(output, 4);
            radix4_stage!(output, 16);
            radix2_stage!(output, 32);
            radix2_stage!(output, 64);
            radix2_stage!(output, 128);
            radix2_stage!(output, 256);
        }
        output
    }
}

// Odd-length butterflies use fixed-capacity pair storage so `N / 2` never needs
// to be expressed as an array length or another const generic parameter.
struct OddButterfly<const N: usize, const SWAP: bool = false>;

impl<const N: usize, const SWAP: bool> OddButterfly<N, SWAP> {
    // Reversing all non-DC inputs exchanges the two members of each pair.
    #[inline(always)]
    fn pair(r: usize) -> (usize, usize) {
        let (a, b) = Self::INPUT_PAIRS[r];
        if SWAP {
            (b, a)
        } else {
            (a, b)
        }
    }

    const INPUT_PAIRS: [(usize, usize); MAX_ODD_HALF] = {
        let mut pairs = [(0, 0); MAX_ODD_HALF];
        let mut i = 0;
        while i < N / 2 && i < MAX_ODD_HALF {
            pairs[i] = (i + 1, N - 1 - i);
            i += 1;
        }
        pairs
    };

    #[inline(always)]
    fn split_complex<const INVERSE: bool, T: FftScalar>(
        input: &[Complex<T>; N],
        output: &mut [Complex<T>; N],
    ) {
        let zero = T::zero();
        let half = N / 2;
        let mut dc = input[0];
        let mut r = 0;
        while r < half {
            let (a, b) = Self::pair(r);
            dc.re = dc.re + (input[a].re + input[b].re);
            dc.im = dc.im + (input[a].im + input[b].im);
            r += 1;
        }

        output[0] = dc;
        let mut k = 0;
        while k < half {
            let mut even_re = input[0].re;
            let mut even_im = input[0].im;
            let mut odd_re = zero;
            let mut odd_im = zero;
            let mut r = 0;
            while r < half {
                let (a, b) = Self::pair(r);
                let sum_re = input[a].re + input[b].re;
                let sum_im = input[a].im + input[b].im;
                let diff_re = input[a].re - input[b].re;
                let diff_im = input[a].im - input[b].im;
                let root = Roots::<N>::VALUES[((k + 1) * (r + 1)) % N];
                let wr = from_f64_internal::<T>(root.re);
                let wi = from_f64_internal::<T>(root.im);
                even_re = sum_re.mul_add(wr, even_re);
                even_im = sum_im.mul_add(wr, even_im);
                odd_re = diff_re.mul_add(wi, odd_re);
                odd_im = diff_im.mul_add(wi, odd_im);
                r += 1;
            }
            let (odd_out_re, odd_out_im) = if INVERSE {
                (-odd_im, odd_re)
            } else {
                (odd_im, -odd_re)
            };
            output[k + 1] = Complex::new(even_re + odd_out_re, even_im + odd_out_im);
            output[N - 1 - k] = Complex::new(even_re - odd_out_re, even_im - odd_out_im);
            k += 1;
        }
    }

    #[inline(always)]
    fn split<const INVERSE: bool, T: FftScalar>(input: Split<T, N>) -> Split<T, N> {
        if N <= 15 {
            Self::split_unrolled::<INVERSE, T>(input)
        } else {
            Self::split_direct::<INVERSE, T>(input)
        }
    }

    #[inline(always)]
    fn split_direct<const INVERSE: bool, T: FftScalar>(input: Split<T, N>) -> Split<T, N> {
        let zero = T::zero();
        let half = N / 2;
        let mut sums_re = [zero; MAX_ODD_HALF];
        let mut sums_im = [zero; MAX_ODD_HALF];
        let mut diffs_re = [zero; MAX_ODD_HALF];
        let mut diffs_im = [zero; MAX_ODD_HALF];
        let mut dc_re = input.re[0];
        let mut dc_im = input.im[0];

        let mut r = 0;
        while r < half {
            let (a, b) = Self::INPUT_PAIRS[r];
            sums_re[r] = input.re[a] + input.re[b];
            sums_im[r] = input.im[a] + input.im[b];
            diffs_re[r] = input.re[a] - input.re[b];
            diffs_im[r] = input.im[a] - input.im[b];
            dc_re = dc_re + sums_re[r];
            dc_im = dc_im + sums_im[r];
            r += 1;
        }

        let mut out = Split {
            re: [zero; N],
            im: [zero; N],
        };
        out.re[0] = dc_re;
        out.im[0] = dc_im;

        let mut k = 0;
        let lanes = ScalarBackendOf::<T>::LANES;
        let zero_vector = ScalarBackendOf::<T>::splat(zero);
        while k + lanes <= half {
            let mut even_re = ScalarBackendOf::<T>::splat(input.re[0]);
            let mut even_im = ScalarBackendOf::<T>::splat(input.im[0]);
            let mut odd_re = zero_vector;
            let mut odd_im = zero_vector;
            let mut r = 0;
            while r < half {
                let mut tw_re = [zero; MAX_SIMD_LANES];
                let mut tw_im = [zero; MAX_SIMD_LANES];
                let mut lane = 0;
                while lane < lanes {
                    let exponent = ((k + lane + 1) * (r + 1)) % N;
                    let root = Roots::<N>::VALUES[exponent];
                    tw_re[lane] = T::from_f64(root.re);
                    tw_im[lane] = T::from_f64(root.im);
                    lane += 1;
                }
                // SAFETY: all active lanes were initialized above.
                let (wr, wi) = unsafe {
                    (
                        ScalarBackendOf::<T>::load(tw_re.as_ptr()),
                        ScalarBackendOf::<T>::load(tw_im.as_ptr()),
                    )
                };
                even_re = ScalarBackendOf::<T>::mul_add(
                    ScalarBackendOf::<T>::splat(sums_re[r]),
                    wr,
                    even_re,
                );
                even_im = ScalarBackendOf::<T>::mul_add(
                    ScalarBackendOf::<T>::splat(sums_im[r]),
                    wr,
                    even_im,
                );
                odd_re = ScalarBackendOf::<T>::mul_add(
                    ScalarBackendOf::<T>::splat(diffs_re[r]),
                    wi,
                    odd_re,
                );
                odd_im = ScalarBackendOf::<T>::mul_add(
                    ScalarBackendOf::<T>::splat(diffs_im[r]),
                    wi,
                    odd_im,
                );
                r += 1;
            }
            let (odd_out_re, odd_out_im) = if INVERSE {
                (ScalarBackendOf::<T>::sub(zero_vector, odd_im), odd_re)
            } else {
                (odd_im, ScalarBackendOf::<T>::sub(zero_vector, odd_re))
            };
            let low_re = ScalarBackendOf::<T>::add(even_re, odd_out_re);
            let low_im = ScalarBackendOf::<T>::add(even_im, odd_out_im);
            let high_re = ScalarBackendOf::<T>::sub(even_re, odd_out_re);
            let high_im = ScalarBackendOf::<T>::sub(even_im, odd_out_im);
            let mut low_re_lanes = [zero; MAX_SIMD_LANES];
            let mut low_im_lanes = [zero; MAX_SIMD_LANES];
            let mut high_re_lanes = [zero; MAX_SIMD_LANES];
            let mut high_im_lanes = [zero; MAX_SIMD_LANES];
            // SAFETY: each temporary has space for all active lanes.
            unsafe {
                ScalarBackendOf::<T>::store(low_re_lanes.as_mut_ptr(), low_re);
                ScalarBackendOf::<T>::store(low_im_lanes.as_mut_ptr(), low_im);
                ScalarBackendOf::<T>::store(high_re_lanes.as_mut_ptr(), high_re);
                ScalarBackendOf::<T>::store(high_im_lanes.as_mut_ptr(), high_im);
            }
            let mut lane = 0;
            while lane < lanes {
                out.re[k + lane + 1] = low_re_lanes[lane];
                out.im[k + lane + 1] = low_im_lanes[lane];
                out.re[N - 1 - (k + lane)] = high_re_lanes[lane];
                out.im[N - 1 - (k + lane)] = high_im_lanes[lane];
                lane += 1;
            }
            k += lanes;
        }
        while k < half {
            let mut even_re = input.re[0];
            let mut even_im = input.im[0];
            let mut odd_re = zero;
            let mut odd_im = zero;
            let mut r = 0;
            while r < half {
                let root = Roots::<N>::VALUES[((k + 1) * (r + 1)) % N];
                let wr = from_f64_internal::<T>(root.re);
                let wi = from_f64_internal::<T>(root.im);
                even_re = even_re + sums_re[r] * wr;
                even_im = even_im + sums_im[r] * wr;
                odd_re = odd_re + diffs_re[r] * wi;
                odd_im = odd_im + diffs_im[r] * wi;
                r += 1;
            }
            let even = Complex::new(even_re, even_im);
            let odd = rotate_odd::<INVERSE, T>(Complex::new(odd_re, odd_im));
            out.re[k + 1] = even.re + odd.re;
            out.im[k + 1] = even.im + odd.im;
            out.re[N - 1 - k] = even.re - odd.re;
            out.im[N - 1 - k] = even.im - odd.im;
            k += 1;
        }
        out
    }

    #[inline(always)]
    fn split_unrolled<const INVERSE: bool, T: FftScalar>(input: Split<T, N>) -> Split<T, N> {
        let zero = T::zero();
        let half = N / 2;
        let mut sums_re = [zero; MAX_ODD_HALF];
        let mut sums_im = [zero; MAX_ODD_HALF];
        let mut diffs_re = [zero; MAX_ODD_HALF];
        let mut diffs_im = [zero; MAX_ODD_HALF];
        let mut dc_re = input.re[0];
        let mut dc_im = input.im[0];

        macro_rules! prepare_pair {
            ($r:literal) => {
                if half > $r {
                    let (a_idx, b_idx) = Self::pair($r);
                    sums_re[$r] = input.re[a_idx] + input.re[b_idx];
                    sums_im[$r] = input.im[a_idx] + input.im[b_idx];
                    diffs_re[$r] = input.re[a_idx] - input.re[b_idx];
                    diffs_im[$r] = input.im[a_idx] - input.im[b_idx];
                    dc_re = dc_re + sums_re[$r];
                    dc_im = dc_im + sums_im[$r];
                }
            };
        }

        prepare_pair!(0);
        prepare_pair!(1);
        prepare_pair!(2);
        prepare_pair!(3);
        prepare_pair!(4);
        prepare_pair!(5);
        prepare_pair!(6);

        let mut out = Split {
            re: [zero; N],
            im: [zero; N],
        };
        out.re[0] = dc_re;
        out.im[0] = dc_im;

        macro_rules! store_row {
            ($k:literal) => {
                if half > $k {
                    let mut even_re = input.re[0];
                    let mut even_im = input.im[0];
                    let mut odd_re = zero;
                    let mut odd_im = zero;
                    macro_rules! term {
                        ($r:literal) => {
                            let root = Roots::<N>::VALUES[((($k + 1) * ($r + 1)) % N)];
                            let wr = from_f64_internal::<T>(root.re);
                            let wi = from_f64_internal::<T>(root.im);
                            even_re = sums_re[$r].mul_add(wr, even_re);
                            even_im = sums_im[$r].mul_add(wr, even_im);
                            odd_re = diffs_re[$r].mul_add(wi, odd_re);
                            odd_im = diffs_im[$r].mul_add(wi, odd_im);
                        };
                    }
                    term!(0);
                    term!(1);
                    term!(2);
                    term!(3);
                    term!(4);
                    term!(5);
                    term!(6);
                    let even = Complex::new(even_re, even_im);
                    let odd = rotate_odd::<INVERSE, T>(Complex::new(odd_re, odd_im));
                    out.re[$k + 1] = even.re + odd.re;
                    out.im[$k + 1] = even.im + odd.im;
                    out.re[N - 1 - $k] = even.re - odd.re;
                    out.im[N - 1 - $k] = even.im - odd.im;
                }
            };
        }

        store_row!(0);
        store_row!(1);
        store_row!(2);
        store_row!(3);
        store_row!(4);
        store_row!(5);
        store_row!(6);
        out
    }
}

#[inline(always)]
fn radix3_values<T: FftScalar, const INVERSE: bool>(
    x0: (T, T),
    x1: (T, T),
    x2: (T, T),
) -> ((T, T), (T, T), (T, T)) {
    let half = T::HALF;
    let scale = T::SQRT3_OVER_2;
    let direction = if INVERSE { -T::one() } else { T::one() };
    let sum_re = x1.0 + x2.0;
    let sum_im = x1.1 + x2.1;
    let difference_re = x1.0 - x2.0;
    let difference_im = x1.1 - x2.1;
    let even_re = x0.0 - sum_re * half;
    let even_im = x0.1 - sum_im * half;
    let odd_re = difference_im * scale * direction;
    let odd_im = -difference_re * scale * direction;
    (
        (x0.0 + sum_re, x0.1 + sum_im),
        (even_re + odd_re, even_im + odd_im),
        (even_re - odd_re, even_im - odd_im),
    )
}

// A pair of radix-3 passes for plans whose const factorization is [3, 3].
struct Radix3Square<const N: usize, const INVERSE: bool>;

impl<const N: usize, const INVERSE: bool> Radix3Square<N, INVERSE> {
    #[inline(always)]
    fn finish<const K: usize, T: FftRoots<N>>(
        x0: (T, T),
        mut x1: (T, T),
        mut x2: (T, T),
        output: &mut Split<T, N>,
    ) {
        let tw1 = scalar_twiddle::<N, INVERSE, T>(K);
        x1 = (
            x1.0.mul_add(tw1.re, -x1.1 * tw1.im),
            x1.1.mul_add(tw1.re, x1.0 * tw1.im),
        );
        let tw2 = scalar_twiddle::<N, INVERSE, T>(2 * K);
        x2 = (
            x2.0.mul_add(tw2.re, -x2.1 * tw2.im),
            x2.1.mul_add(tw2.re, x2.0 * tw2.im),
        );
        let (value0, value1, value2) = radix3_values::<T, INVERSE>(x0, x1, x2);
        output.re[K] = value0.0;
        output.im[K] = value0.1;
        output.re[K + 3] = value1.0;
        output.im[K + 3] = value1.1;
        output.re[K + 6] = value2.0;
        output.im[K + 6] = value2.1;
    }

    #[inline(always)]
    fn split<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        if N < 9 {
            return input;
        }
        let row0 = radix3_values::<T, INVERSE>(
            (input.re[0], input.im[0]),
            (input.re[3], input.im[3]),
            (input.re[6], input.im[6]),
        );
        let row1 = radix3_values::<T, INVERSE>(
            (input.re[1], input.im[1]),
            (input.re[4], input.im[4]),
            (input.re[7], input.im[7]),
        );
        let row2 = radix3_values::<T, INVERSE>(
            (input.re[2], input.im[2]),
            (input.re[5], input.im[5]),
            (input.re[8], input.im[8]),
        );
        let mut output = Split {
            re: [T::zero(); N],
            im: [T::zero(); N],
        };
        Self::finish::<0, T>(row0.0, row1.0, row2.0, &mut output);
        Self::finish::<1, T>(row0.1, row1.1, row2.1, &mut output);
        Self::finish::<2, T>(row0.2, row1.2, row2.2, &mut output);
        output
    }
}

// Six-step 9x9 decomposition. Each radix-9 pass transforms nine independent
// rows at once, so the SIMD lanes span rows even when each individual 9-point
// transform has no long inner dimension.
struct Radix9Square<T, const N: usize, const INVERSE: bool>(core::marker::PhantomData<T>);

#[derive(Copy, Clone)]
struct ComplexVector<V: Copy> {
    re: V,
    im: V,
}

#[inline(always)]
fn vector_radix3<T: FftScalar, B: SimdBackend<T>, const INVERSE: bool>(
    x0: ComplexVector<B::Vector>,
    x1: ComplexVector<B::Vector>,
    x2: ComplexVector<B::Vector>,
) -> [ComplexVector<B::Vector>; 3] {
    let zero = B::splat(T::zero());
    let sum_re = B::add(x1.re, x2.re);
    let sum_im = B::add(x1.im, x2.im);
    let difference_re = B::sub(x1.re, x2.re);
    let difference_im = B::sub(x1.im, x2.im);
    let half = B::splat(T::HALF);
    let even_re = B::mul_add(B::sub(zero, sum_re), half, x0.re);
    let even_im = B::mul_add(B::sub(zero, sum_im), half, x0.im);
    let direction = if INVERSE { -T::one() } else { T::one() };
    let scale = B::splat(T::SQRT3_OVER_2 * direction);
    let odd_re = B::mul(difference_im, scale);
    let odd_im = B::mul(B::sub(zero, difference_re), scale);
    [
        ComplexVector {
            re: B::add(x0.re, sum_re),
            im: B::add(x0.im, sum_im),
        },
        ComplexVector {
            re: B::add(even_re, odd_re),
            im: B::add(even_im, odd_im),
        },
        ComplexVector {
            re: B::sub(even_re, odd_re),
            im: B::sub(even_im, odd_im),
        },
    ]
}

mod interleaved;

// A const-data 9-point kernel: the three nontrivial twiddles are fixed at
// compile time, while its generic backend runs the same butterfly on SIMD
// batches or scalar tails.
struct Butterfly9<T, const N: usize, const INVERSE: bool>(core::marker::PhantomData<T>);

impl<T: FftRoots<N>, const N: usize, const INVERSE: bool> Butterfly9<T, N, INVERSE> {
    const TWIDDLE_RE: [T; 3] = [
        <T as FftRoots<N>>::ROOT_RE[N / 9],
        <T as FftRoots<N>>::ROOT_RE[2 * N / 9],
        <T as FftRoots<N>>::ROOT_RE[4 * N / 9],
    ];
    const TWIDDLE_IM: [T; 3] = [
        <T as FftRoots<N>>::ROOT_IM[N / 9],
        <T as FftRoots<N>>::ROOT_IM[2 * N / 9],
        <T as FftRoots<N>>::ROOT_IM[4 * N / 9],
    ];

    #[inline(always)]
    fn multiply<B: SimdBackend<T>>(
        value: ComplexVector<B::Vector>,
        twiddle: usize,
    ) -> ComplexVector<B::Vector> {
        let zero = B::splat(T::zero());
        let wr = B::splat(Self::TWIDDLE_RE[twiddle]);
        let raw_wi = Self::TWIDDLE_IM[twiddle];
        let wi = B::splat(if INVERSE { raw_wi } else { -raw_wi });
        ComplexVector {
            re: B::mul_add(value.re, wr, B::mul(value.im, B::sub(zero, wi))),
            im: B::mul_add(value.im, wr, B::mul(value.re, wi)),
        }
    }

    #[inline(always)]
    fn apply<B: SimdBackend<T>>(
        values: [ComplexVector<B::Vector>; 9],
    ) -> [ComplexVector<B::Vector>; 9] {
        let mid0 = vector_radix3::<T, B, INVERSE>(values[0], values[3], values[6]);
        let mut mid1 = vector_radix3::<T, B, INVERSE>(values[1], values[4], values[7]);
        let mut mid2 = vector_radix3::<T, B, INVERSE>(values[2], values[5], values[8]);

        mid1[1] = Self::multiply::<B>(mid1[1], 0);
        mid1[2] = Self::multiply::<B>(mid1[2], 1);
        mid2[1] = Self::multiply::<B>(mid2[1], 1);
        mid2[2] = Self::multiply::<B>(mid2[2], 2);

        let row0 = vector_radix3::<T, B, INVERSE>(mid0[0], mid1[0], mid2[0]);
        let row1 = vector_radix3::<T, B, INVERSE>(mid0[1], mid1[1], mid2[1]);
        let row2 = vector_radix3::<T, B, INVERSE>(mid0[2], mid1[2], mid2[2]);

        [
            row0[0], row1[0], row2[0], row0[1], row1[1], row2[1], row0[2], row1[2], row2[2],
        ]
    }
}

impl<T: FftRoots<N>, const N: usize, const INVERSE: bool> Radix9Square<T, N, INVERSE> {
    const TWIDDLE_RE: [T; 81] = {
        let mut values = [<T as FftRoots<N>>::ROOT_RE[0]; 81];
        let mut row = 0;
        while row < 9 {
            let mut column = 0;
            while column < 9 {
                let exponent = (row * column) % N;
                values[row * 9 + column] = <T as FftRoots<N>>::ROOT_RE[exponent];
                column += 1;
            }
            row += 1;
        }
        values
    };

    const TWIDDLE_IM: [T; 81] = {
        let mut values = [<T as FftRoots<N>>::ROOT_IM[0]; 81];
        let mut row = 0;
        while row < 9 {
            let mut column = 0;
            while column < 9 {
                let exponent = (row * column) % N;
                values[row * 9 + column] = <T as FftRoots<N>>::ROOT_IM[exponent];
                column += 1;
            }
            row += 1;
        }
        values
    };

    #[inline(always)]
    fn split(input: Split<T, N>) -> Split<T, N> {
        let input = CooleyBuffer::from_split(input);
        let mut first_pass = CooleyBuffer::uninit();

        // The input is row-major as nine rows of nine values. For each column,
        // run a 9-point transform down the rows, batching adjacent columns in
        // SIMD lanes. root_scale = 0 omits the between-pass twiddle here.
        Self::combine_pass::<T::Simd>(&input, &mut first_pass);

        let mut second_pass = CooleyBuffer::uninit();
        let mut row = 0;
        while row < 9 {
            let mut column = 0;
            while column < 9 {
                let source = column * 9 + row;
                let destination = row * 9 + column;
                let twiddle_index = destination;
                let twiddle_re = Self::TWIDDLE_RE[twiddle_index];
                let raw_twiddle_im = Self::TWIDDLE_IM[twiddle_index];
                let twiddle_im = if INVERSE {
                    raw_twiddle_im
                } else {
                    -raw_twiddle_im
                };
                let value_re = first_pass.read_re(source);
                let value_im = first_pass.read_im(source);
                second_pass.write_re(
                    destination,
                    value_re.mul_add(twiddle_re, -value_im * twiddle_im),
                );
                second_pass.write_im(
                    destination,
                    value_im.mul_add(twiddle_re, value_re * twiddle_im),
                );
                column += 1;
            }
            row += 1;
        }

        let mut output = CooleyBuffer::uninit();
        // The transpose above makes each second-dimension 9-point FFT a row
        // batch too. The resulting [frequency_row][frequency_column] order is
        // the natural one-dimensional FFT order.
        Self::combine_pass::<T::Simd>(&second_pass, &mut output);
        output.into_split()
    }

    #[inline(always)]
    fn combine_pass<B: SimdBackend<T>>(
        input: &CooleyBuffer<T, N>,
        output: &mut CooleyBuffer<T, N>,
    ) {
        let lanes = B::LANES;
        let input_re = input.re.as_ptr().cast::<T>();
        let input_im = input.im.as_ptr().cast::<T>();
        let output_re = output.re.as_mut_ptr().cast::<T>();
        let output_im = output.im.as_mut_ptr().cast::<T>();
        let zero = B::splat(T::zero());
        let mut q = 0;
        while q + lanes <= 9 {
            let mut values = [ComplexVector { re: zero, im: zero }; 9];
            let mut branch = 0;
            while branch < 9 {
                let index = branch * 9 + q;
                // SAFETY: q + lanes <= 9, so this branch has a complete
                // contiguous SIMD batch of initialized input values.
                unsafe {
                    values[branch] = ComplexVector {
                        re: B::load(input_re.add(index)),
                        im: B::load(input_im.add(index)),
                    };
                }
                branch += 1;
            }

            let transformed = Butterfly9::<T, N, INVERSE>::apply::<B>(values);
            branch = 0;
            while branch < 9 {
                let index = branch * 9 + q;
                // SAFETY: each output branch reserves q..q+lanes slots and
                // distinct branches occupy disjoint ranges.
                unsafe {
                    B::store(output_re.add(index), transformed[branch].re);
                    B::store(output_im.add(index), transformed[branch].im);
                }
                branch += 1;
            }
            q += lanes;
        }

        while q < 9 {
            let mut values = [ComplexVector {
                re: [T::zero(); 1],
                im: [T::zero(); 1],
            }; 9];
            let mut branch = 0;
            while branch < 9 {
                let index = branch * 9 + q;
                values[branch] = ComplexVector {
                    re: [input.read_re(index)],
                    im: [input.read_im(index)],
                };
                branch += 1;
            }
            let transformed = Butterfly9::<T, N, INVERSE>::apply::<ScalarBackend<T>>(values);
            branch = 0;
            while branch < 9 {
                let index = branch * 9 + q;
                output.write_re(index, transformed[branch].re[0]);
                output.write_im(index, transformed[branch].im[0]);
                branch += 1;
            }
            q += 1;
        }
    }
}

// Decompose lengths of the form 3 * 2^m into three strided power-of-two FFTs,
// then combine them with a radix-3 butterfly. The fixed-capacity buffers keep
// this generic without requiring `[T; N / 3]` (which Rust cannot express).
struct Radix3PowerOfTwo<const N: usize, const INVERSE: bool>;

impl<const N: usize, const INVERSE: bool> Radix3PowerOfTwo<N, INVERSE> {
    #[inline(always)]
    fn radix2<T: FftRoots<N>>(mut values: Split<T, N>, len: usize) -> Split<T, N> {
        let zero = T::zero();
        let mut permuted = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut i = 0;
        while i < len {
            let mut source = i;
            let mut reversed = 0;
            let mut bit = 0;
            while bit < len.trailing_zeros() {
                reversed = (reversed << 1) | (source & 1);
                source >>= 1;
                bit += 1;
            }
            permuted.re[i] = values.re[reversed];
            permuted.im[i] = values.im[reversed];
            i += 1;
        }
        values = permuted;

        let mut stage_len = 2;
        while stage_len <= len {
            let half = stage_len / 2;
            // The sub-FFT roots are W_(N/3), represented by the parent
            // table W_N, so stage twiddles use N / stage_len.
            let root_scale = N / stage_len;
            let mut base = 0;
            while base < len {
                let mut j = 0;
                while j < half {
                    let a = base + j;
                    let b = a + half;
                    let tw = scalar_twiddle::<N, INVERSE, T>(j * root_scale);
                    let tr = values.re[b].mul_add(tw.re, -values.im[b] * tw.im);
                    let ti = values.im[b].mul_add(tw.re, values.re[b] * tw.im);
                    let ar = values.re[a];
                    let ai = values.im[a];
                    values.re[a] = ar + tr;
                    values.im[a] = ai + ti;
                    values.re[b] = ar - tr;
                    values.im[b] = ai - ti;
                    j += 1;
                }
                base += stage_len;
            }
            stage_len *= 2;
        }
        values
    }

    #[inline(always)]
    fn split<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        let zero = T::zero();
        let len = N / 3;
        let mut row0 = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut row1 = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut row2 = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut j = 0;
        while j < len {
            row0.re[j] = input.re[3 * j];
            row0.im[j] = input.im[3 * j];
            row1.re[j] = input.re[3 * j + 1];
            row1.im[j] = input.im[3 * j + 1];
            row2.re[j] = input.re[3 * j + 2];
            row2.im[j] = input.im[3 * j + 2];
            j += 1;
        }
        let row0 = Self::radix2(row0, len);
        let row1 = Self::radix2(row1, len);
        let row2 = Self::radix2(row2, len);

        let mut output = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut k = 0;
        while k < len {
            let tw1 = scalar_twiddle::<N, INVERSE, T>(k);
            let tw2 = scalar_twiddle::<N, INVERSE, T>(2 * k);
            let x0 = (row0.re[k], row0.im[k]);
            let x1 = (
                row1.re[k].mul_add(tw1.re, -row1.im[k] * tw1.im),
                row1.im[k].mul_add(tw1.re, row1.re[k] * tw1.im),
            );
            let x2 = (
                row2.re[k].mul_add(tw2.re, -row2.im[k] * tw2.im),
                row2.im[k].mul_add(tw2.re, row2.re[k] * tw2.im),
            );
            let values = radix3_values::<T, INVERSE>(x0, x1, x2);
            output.re[k] = values.0 .0;
            output.im[k] = values.0 .1;
            output.re[k + len] = values.1 .0;
            output.im[k + len] = values.1 .1;
            output.re[k + 2 * len] = values.2 .0;
            output.im[k + 2 * len] = values.2 .1;
            k += 1;
        }
        output
    }
}

// Large odd DFTs use the same symmetric-pair butterfly whether they appear as
// a standalone transform or as a Cooley-Tukey stage. Its roots are laid out by
// pair and then by adjacent output frequency so each SIMD batch can load them
// directly.
struct PrimeButterfly<T, const N: usize, const INVERSE: bool, const DEPTH: usize>(
    core::marker::PhantomData<T>,
);

// Smaller radices were slower with two batches on the measured host.
const MIN_BATCHED_PRIME_RADIX: usize = 53;

impl<T: FftRoots<N>, const N: usize, const INVERSE: bool, const DEPTH: usize>
    PrimeButterfly<T, N, INVERSE, DEPTH>
{
    const RADIX: usize = if DEPTH == MAX_FACTORS {
        N
    } else if CooleyTukey::<N, INVERSE>::FACTORIZATION.len > DEPTH {
        CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[DEPTH]
    } else {
        1
    };

    // Store one two-vector frequency block for all input pairs contiguously.
    // The final partial block retains pair-major order with a shorter stride.
    const fn offset(pair: usize, k: usize) -> usize {
        let half = Self::RADIX / 2;
        if cfg!(feature = "planner-audit-blocked")
            && DEPTH == MAX_FACTORS
            && N >= MIN_BATCHED_PRIME_RADIX
        {
            let block = 2 * T::Simd::LANES;
            let start = k / block * block;
            let remaining = half - start;
            let stride = if remaining < block { remaining } else { block };
            start * half + pair * stride + (k - start)
        } else {
            pair * half + k
        }
    }

    const TWIDDLE_RE: [T; MAX_ODD_HALF * MAX_ODD_HALF] = {
        let mut table = [<T as FftRoots<N>>::ROOT_RE[0]; MAX_ODD_HALF * MAX_ODD_HALF];
        if Self::RADIX > 1 {
            let root_scale = N / Self::RADIX;
            let half = Self::RADIX / 2;
            let mut pair = 0;
            while pair < half {
                let mut frequency = 0;
                while frequency < half {
                    let exponent = ((frequency + 1) * (pair + 1) * root_scale) % N;
                    table[Self::offset(pair, frequency)] = <T as FftRoots<N>>::ROOT_RE[exponent];
                    frequency += 1;
                }
                pair += 1;
            }
        }
        table
    };

    const TWIDDLE_IM: [T; MAX_ODD_HALF * MAX_ODD_HALF] = {
        let mut table = [<T as FftRoots<N>>::ROOT_IM[0]; MAX_ODD_HALF * MAX_ODD_HALF];
        if Self::RADIX > 1 {
            let root_scale = N / Self::RADIX;
            let half = Self::RADIX / 2;
            let mut pair = 0;
            while pair < half {
                let mut frequency = 0;
                while frequency < half {
                    let exponent = ((frequency + 1) * (pair + 1) * root_scale) % N;
                    table[Self::offset(pair, frequency)] = <T as FftRoots<N>>::ROOT_IM[exponent];
                    frequency += 1;
                }
                pair += 1;
            }
        }
        table
    };

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn combine_in_place<B: SimdBackend<T>>(
        buffer: &mut CooleyBuffer<T, N>,
        output_start: usize,
        radix: usize,
    ) {
        debug_assert_eq!(radix, Self::RADIX);
        debug_assert!(radix > 13 && radix % 2 == 1);
        const { assert!(B::LANES > 0 && B::LANES <= MAX_SIMD_LANES) };

        let lanes = B::LANES;
        let half = radix / 2;
        let zero = B::splat(T::zero());
        let mut pair_sums_re = [T::zero(); MAX_ODD_HALF];
        let mut pair_sums_im = [T::zero(); MAX_ODD_HALF];
        let mut pair_diffs_re = [T::zero(); MAX_ODD_HALF];
        let mut pair_diffs_im = [T::zero(); MAX_ODD_HALF];
        let x0_re = buffer.read_re(output_start);
        let x0_im = buffer.read_im(output_start);
        let mut dc_re = x0_re;
        let mut dc_im = x0_im;
        let mut pair = 0;
        while pair < half {
            let a = output_start + pair + 1;
            let b = output_start + radix - pair - 1;
            pair_sums_re[pair] = buffer.read_re(a) + buffer.read_re(b);
            pair_sums_im[pair] = buffer.read_im(a) + buffer.read_im(b);
            pair_diffs_re[pair] = buffer.read_re(a) - buffer.read_re(b);
            pair_diffs_im[pair] = buffer.read_im(a) - buffer.read_im(b);
            dc_re = dc_re + pair_sums_re[pair];
            dc_im = dc_im + pair_sums_im[pair];
            pair += 1;
        }
        buffer.write_re(output_start, dc_re);
        buffer.write_im(output_start, dc_im);

        // Take raw pointers after the DC write; the SIMD loops do not reborrow the buffer.
        let output_re = buffer.re.as_mut_ptr().cast::<T>();
        let output_im = buffer.im.as_mut_ptr().cast::<T>();

        let mut k = 0;
        while radix >= MIN_BATCHED_PRIME_RADIX && k + 2 * lanes <= half {
            let mut er0 = B::splat(x0_re);
            let mut ei0 = B::splat(x0_im);
            let mut or0 = zero;
            let mut oi0 = zero;
            let mut er1 = er0;
            let mut ei1 = ei0;
            let mut or1 = zero;
            let mut oi1 = zero;
            let mut pair = 0;
            while pair < half {
                // Both batches lie within the initialized row of twiddles.
                let (wr0, wi0, wr1, wi1) = unsafe {
                    let offset = pair * half + k;
                    (
                        B::load(Self::TWIDDLE_RE.as_ptr().add(offset)),
                        B::load(Self::TWIDDLE_IM.as_ptr().add(offset)),
                        B::load(Self::TWIDDLE_RE.as_ptr().add(offset + lanes)),
                        B::load(Self::TWIDDLE_IM.as_ptr().add(offset + lanes)),
                    )
                };
                let sr = B::splat(pair_sums_re[pair]);
                let si = B::splat(pair_sums_im[pair]);
                let dr = B::splat(pair_diffs_re[pair]);
                let di = B::splat(pair_diffs_im[pair]);
                er0 = B::mul_add(sr, wr0, er0);
                ei0 = B::mul_add(si, wr0, ei0);
                or0 = B::mul_add(dr, wi0, or0);
                oi0 = B::mul_add(di, wi0, oi0);
                er1 = B::mul_add(sr, wr1, er1);
                ei1 = B::mul_add(si, wr1, ei1);
                or1 = B::mul_add(dr, wi1, or1);
                oi1 = B::mul_add(di, wi1, oi1);
                pair += 1;
            }
            for (offset, er, ei, or, oi) in [(0, er0, ei0, or0, oi0), (lanes, er1, ei1, or1, oi1)] {
                let (odd_re, odd_im) = if INVERSE {
                    (B::sub(zero, oi), or)
                } else {
                    (oi, B::sub(zero, or))
                };
                let low = output_start + k + offset + 1;
                let high = output_start + radix - k - offset - lanes;
                // SAFETY: both low and high batches are within the output buffer.
                unsafe {
                    B::store(output_re.add(low), B::add(er, odd_re));
                    B::store(output_im.add(low), B::add(ei, odd_im));
                    B::store(output_re.add(high), B::reverse_lanes(B::sub(er, odd_re)));
                    B::store(output_im.add(high), B::reverse_lanes(B::sub(ei, odd_im)));
                }
            }
            k += 2 * lanes;
        }
        while k + lanes <= half {
            let mut even_re = B::splat(x0_re);
            let mut even_im = B::splat(x0_im);
            let mut odd_re = zero;
            let mut odd_im = zero;
            let mut pair = 0;
            while pair < half {
                // SAFETY: k + lanes <= half, so this contiguous twiddle slice
                // is initialized in the const table.
                let (wr, wi) = unsafe {
                    (
                        B::load(Self::TWIDDLE_RE.as_ptr().add(pair * half + k)),
                        B::load(Self::TWIDDLE_IM.as_ptr().add(pair * half + k)),
                    )
                };
                even_re = B::mul_add(B::splat(pair_sums_re[pair]), wr, even_re);
                even_im = B::mul_add(B::splat(pair_sums_im[pair]), wr, even_im);
                odd_re = B::mul_add(B::splat(pair_diffs_re[pair]), wi, odd_re);
                odd_im = B::mul_add(B::splat(pair_diffs_im[pair]), wi, odd_im);
                pair += 1;
            }

            let (odd_out_re, odd_out_im) = if INVERSE {
                (B::sub(zero, odd_im), odd_re)
            } else {
                (odd_im, B::sub(zero, odd_re))
            };
            let low_start = output_start + k + 1;
            let high_start = output_start + radix - k - lanes;
            // SAFETY: low output frequencies are contiguous; reverse lanes
            // orders the paired high frequencies contiguously too.
            unsafe {
                B::store(output_re.add(low_start), B::add(even_re, odd_out_re));
                B::store(output_im.add(low_start), B::add(even_im, odd_out_im));
                B::store(
                    output_re.add(high_start),
                    B::reverse_lanes(B::sub(even_re, odd_out_re)),
                );
                B::store(
                    output_im.add(high_start),
                    B::reverse_lanes(B::sub(even_im, odd_out_im)),
                );
            }
            k += lanes;
        }

        while k < half {
            let mut even_re = x0_re;
            let mut even_im = x0_im;
            let mut odd_re = T::zero();
            let mut odd_im = T::zero();
            let mut pair = 0;
            while pair < half {
                let twiddle = pair * half + k;
                even_re = pair_sums_re[pair].mul_add(Self::TWIDDLE_RE[twiddle], even_re);
                even_im = pair_sums_im[pair].mul_add(Self::TWIDDLE_RE[twiddle], even_im);
                odd_re = pair_diffs_re[pair].mul_add(Self::TWIDDLE_IM[twiddle], odd_re);
                odd_im = pair_diffs_im[pair].mul_add(Self::TWIDDLE_IM[twiddle], odd_im);
                pair += 1;
            }
            let (odd_out_re, odd_out_im) = if INVERSE {
                (-odd_im, odd_re)
            } else {
                (odd_im, -odd_re)
            };
            let frequency = k + 1;
            buffer.write_re(output_start + frequency, even_re + odd_out_re);
            buffer.write_im(output_start + frequency, even_im + odd_out_im);
            buffer.write_re(output_start + radix - frequency, even_re - odd_out_re);
            buffer.write_im(output_start + radix - frequency, even_im - odd_out_im);
            k += 1;
        }
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn combine_out_of_place<B: SimdBackend<T>>(
        scratch: &CooleyBuffer<T, N>,
        output: &mut CooleyBuffer<T, N>,
        output_start: usize,
        radix: usize,
    ) where
        T: FftScalar<Simd = B>,
    {
        debug_assert_eq!(radix, Self::RADIX);
        debug_assert!(radix > 13 && radix % 2 == 1);
        const { assert!(B::LANES > 0 && B::LANES <= MAX_SIMD_LANES) };

        let lanes = B::LANES;
        let half = radix / 2;
        let zero = B::splat(T::zero());
        let mut pair_sums_re = [T::zero(); MAX_ODD_HALF];
        let mut pair_sums_im = [T::zero(); MAX_ODD_HALF];
        let mut pair_diffs_re = [T::zero(); MAX_ODD_HALF];
        let mut pair_diffs_im = [T::zero(); MAX_ODD_HALF];
        let x0_re = scratch.read_re(output_start);
        let x0_im = scratch.read_im(output_start);
        let mut dc_re = x0_re;
        let mut dc_im = x0_im;
        let mut pair = 0;
        while pair < half {
            let a = output_start + pair + 1;
            let b = output_start + radix - pair - 1;
            pair_sums_re[pair] = scratch.read_re(a) + scratch.read_re(b);
            pair_sums_im[pair] = scratch.read_im(a) + scratch.read_im(b);
            pair_diffs_re[pair] = scratch.read_re(a) - scratch.read_re(b);
            pair_diffs_im[pair] = scratch.read_im(a) - scratch.read_im(b);
            dc_re = dc_re + pair_sums_re[pair];
            dc_im = dc_im + pair_sums_im[pair];
            pair += 1;
        }
        output.write_re(output_start, dc_re);
        output.write_im(output_start, dc_im);

        // Take raw pointers after the DC write; the SIMD loops do not reborrow the buffer.
        let output_re = output.re.as_mut_ptr().cast::<T>();
        let output_im = output.im.as_mut_ptr().cast::<T>();

        let mut k = 0;
        while N >= MIN_BATCHED_PRIME_RADIX && k + 2 * lanes <= half {
            let mut er0 = B::splat(x0_re);
            let mut ei0 = B::splat(x0_im);
            let mut or0 = zero;
            let mut oi0 = zero;
            let mut er1 = er0;
            let mut ei1 = ei0;
            let mut or1 = zero;
            let mut oi1 = zero;
            let mut pair = 0;
            while pair < half {
                // SAFETY: k advances by two vectors, so both loads stay
                // within one initialized coefficient block for this pair.
                let (wr0, wi0, wr1, wi1) = unsafe {
                    let offset = Self::offset(pair, k);
                    (
                        B::load(Self::TWIDDLE_RE.as_ptr().add(offset)),
                        B::load(Self::TWIDDLE_IM.as_ptr().add(offset)),
                        B::load(Self::TWIDDLE_RE.as_ptr().add(offset + lanes)),
                        B::load(Self::TWIDDLE_IM.as_ptr().add(offset + lanes)),
                    )
                };
                let sr = B::splat(pair_sums_re[pair]);
                let si = B::splat(pair_sums_im[pair]);
                let dr = B::splat(pair_diffs_re[pair]);
                let di = B::splat(pair_diffs_im[pair]);
                er0 = B::mul_add(sr, wr0, er0);
                ei0 = B::mul_add(si, wr0, ei0);
                or0 = B::mul_add(dr, wi0, or0);
                oi0 = B::mul_add(di, wi0, oi0);
                er1 = B::mul_add(sr, wr1, er1);
                ei1 = B::mul_add(si, wr1, ei1);
                or1 = B::mul_add(dr, wi1, or1);
                oi1 = B::mul_add(di, wi1, oi1);
                pair += 1;
            }
            for (offset, er, ei, or, oi) in [(0, er0, ei0, or0, oi0), (lanes, er1, ei1, or1, oi1)] {
                let (odd_re, odd_im) = if INVERSE {
                    (B::sub(zero, oi), or)
                } else {
                    (oi, B::sub(zero, or))
                };
                let low = output_start + k + offset + 1;
                let high = output_start + radix - k - offset - lanes;
                // SAFETY: both low and high batches are within the output buffer.
                unsafe {
                    B::store(output_re.add(low), B::add(er, odd_re));
                    B::store(output_im.add(low), B::add(ei, odd_im));
                    B::store(output_re.add(high), B::reverse_lanes(B::sub(er, odd_re)));
                    B::store(output_im.add(high), B::reverse_lanes(B::sub(ei, odd_im)));
                }
            }
            k += 2 * lanes;
        }
        while k + lanes <= half {
            let mut even_re = B::splat(x0_re);
            let mut even_im = B::splat(x0_im);
            let mut odd_re = zero;
            let mut odd_im = zero;
            let mut pair = 0;
            while pair < half {
                // SAFETY: the last block contains at least one full vector here.
                let offset = Self::offset(pair, k);
                let (wr, wi) = unsafe {
                    (
                        B::load(Self::TWIDDLE_RE.as_ptr().add(offset)),
                        B::load(Self::TWIDDLE_IM.as_ptr().add(offset)),
                    )
                };
                even_re = B::mul_add(B::splat(pair_sums_re[pair]), wr, even_re);
                even_im = B::mul_add(B::splat(pair_sums_im[pair]), wr, even_im);
                odd_re = B::mul_add(B::splat(pair_diffs_re[pair]), wi, odd_re);
                odd_im = B::mul_add(B::splat(pair_diffs_im[pair]), wi, odd_im);
                pair += 1;
            }

            let (odd_out_re, odd_out_im) = if INVERSE {
                (B::sub(zero, odd_im), odd_re)
            } else {
                (odd_im, B::sub(zero, odd_re))
            };
            let low_start = output_start + k + 1;
            let high_start = output_start + radix - k - lanes;
            // SAFETY: low output frequencies are contiguous; reverse lanes
            // orders the paired high frequencies contiguously too.
            unsafe {
                B::store(output_re.add(low_start), B::add(even_re, odd_out_re));
                B::store(output_im.add(low_start), B::add(even_im, odd_out_im));
                B::store(
                    output_re.add(high_start),
                    B::reverse_lanes(B::sub(even_re, odd_out_re)),
                );
                B::store(
                    output_im.add(high_start),
                    B::reverse_lanes(B::sub(even_im, odd_out_im)),
                );
            }
            k += lanes;
        }

        while k < half {
            let mut even_re = x0_re;
            let mut even_im = x0_im;
            let mut odd_re = T::zero();
            let mut odd_im = T::zero();
            let mut pair = 0;
            while pair < half {
                let twiddle = Self::offset(pair, k);
                even_re = pair_sums_re[pair].mul_add(Self::TWIDDLE_RE[twiddle], even_re);
                even_im = pair_sums_im[pair].mul_add(Self::TWIDDLE_RE[twiddle], even_im);
                odd_re = pair_diffs_re[pair].mul_add(Self::TWIDDLE_IM[twiddle], odd_re);
                odd_im = pair_diffs_im[pair].mul_add(Self::TWIDDLE_IM[twiddle], odd_im);
                pair += 1;
            }
            let (odd_out_re, odd_out_im) = if INVERSE {
                (-odd_im, odd_re)
            } else {
                (odd_im, -odd_re)
            };
            let frequency = k + 1;
            output.write_re(output_start + frequency, even_re + odd_out_re);
            output.write_im(output_start + frequency, even_im + odd_out_im);
            output.write_re(output_start + radix - frequency, even_re - odd_out_re);
            output.write_im(output_start + radix - frequency, even_im - odd_out_im);
            k += 1;
        }
    }

    #[inline(always)]
    fn split(input: Split<T, N>) -> Split<T, N> {
        let scratch = CooleyBuffer::from_split(input);
        let mut output = CooleyBuffer::uninit();
        Self::combine_out_of_place::<T::Simd>(&scratch, &mut output, 0, N);
        output.into_split()
    }
}

// Mixed-radix Cooley-Tukey. Recursion consumes the const factor plan and
// combines each completed stage in place in one fixed-capacity output buffer.
struct CooleyTukey<const N: usize, const INVERSE: bool>;

macro_rules! cooley_stage {
    ($method:ident, $next:ident, $depth:literal, $prefix:expr) => {
        #[inline]
        #[allow(clippy::too_many_arguments)]
        fn $method<T: FftRoots<N>>(
            input: &Split<T, N>,
            input_start: usize,
            input_stride: usize,
            output_start: usize,
            output: &mut CooleyBuffer<T, N>,
        ) {
            let plan = Self::FACTORIZATION;
            if plan.len <= $depth {
                output.write_re(output_start, input.re[input_start]);
                output.write_im(output_start, input.im[input_start]);
                return;
            }

            let len = N / $prefix;
            let radix = plan.factors[$depth];
            let sub_len = len / radix;
            let root_scale = N / len;

            macro_rules! branch {
                ($branch:literal) => {
                    if $branch < radix {
                        Self::$next(
                            input,
                            input_start + $branch * input_stride,
                            input_stride * radix,
                            output_start + $branch * sub_len,
                            output,
                        );
                    }
                };
            }
            branch!(0);
            branch!(1);
            branch!(2);
            branch!(3);
            branch!(4);
            branch!(5);
            branch!(6);

            let mut branch_index = 7;
            while branch_index < radix {
                Self::$next(
                    input,
                    input_start + branch_index * input_stride,
                    input_stride * radix,
                    output_start + branch_index * sub_len,
                    output,
                );
                branch_index += 1;
            }

            if radix == 2 {
                Self::combine_radix2_range_in_place::<T, T::Simd>(
                    output,
                    output_start,
                    sub_len,
                    root_scale,
                );
            } else if radix == 3 {
                Self::combine_radix3_range_in_place::<T, T::Simd>(
                    output,
                    output_start,
                    sub_len,
                    root_scale,
                );
            } else {
                Self::combine_radix_range_in_place::<$depth, T, T::Simd>(
                    output,
                    output_start,
                    sub_len,
                    radix,
                    root_scale,
                );
            }
        }
    };
}

impl<const N: usize, const INVERSE: bool> CooleyTukey<N, INVERSE> {
    const FACTORIZATION: Factorization = factorize(N);

    #[inline(always)]
    fn combine_radix_in_place<const R: usize, T: FftRoots<N>>(
        buffer: &mut CooleyBuffer<T, N>,
        output_start: usize,
        q: usize,
        sub_len: usize,
        root_scale: usize,
    ) {
        let zero = T::zero();
        let mut values = Split {
            re: [zero; R],
            im: [zero; R],
        };
        let mut branch = 0;
        while branch < R {
            let index = output_start + branch * sub_len + q;
            let tw = scalar_twiddle::<N, INVERSE, T>(branch * q * root_scale);
            let xr = buffer.read_re(index);
            let xi = buffer.read_im(index);
            values.re[branch] = xr * tw.re - xi * tw.im;
            values.im[branch] = xr * tw.im + xi * tw.re;
            branch += 1;
        }

        let transformed = OddButterfly::<R>::split::<INVERSE, T>(values);
        let mut frequency = 0;
        while frequency < R {
            let index = output_start + frequency * sub_len + q;
            buffer.write_re(index, transformed.re[frequency]);
            buffer.write_im(index, transformed.im[frequency]);
            frequency += 1;
        }
    }

    #[inline(always)]
    fn combine_leaf_in_place<const R: usize, T: FftRoots<N>>(
        buffer: &mut CooleyBuffer<T, N>,
        output_start: usize,
    ) {
        // A leaf has sub_len = 1, so every cross-stage twiddle is one.
        let zero = T::zero();
        let mut values = Split {
            re: [zero; R],
            im: [zero; R],
        };
        let mut i = 0;
        while i < R {
            values.re[i] = buffer.read_re(output_start + i);
            values.im[i] = buffer.read_im(output_start + i);
            i += 1;
        }
        let transformed = OddButterfly::<R>::split::<INVERSE, T>(values);
        i = 0;
        while i < R {
            buffer.write_re(output_start + i, transformed.re[i]);
            buffer.write_im(output_start + i, transformed.im[i]);
            i += 1;
        }
    }

    #[inline(always)]
    fn combine_radix2_in_place<T: FftRoots<N>>(
        buffer: &mut CooleyBuffer<T, N>,
        output_start: usize,
        q: usize,
        sub_len: usize,
        root_scale: usize,
    ) {
        let a = output_start + q;
        let b = a + sub_len;
        let tw = scalar_twiddle::<N, INVERSE, T>(q * root_scale);
        let ar = buffer.read_re(a);
        let ai = buffer.read_im(a);
        let br = buffer.read_re(b);
        let bi = buffer.read_im(b);
        let tr = br * tw.re - bi * tw.im;
        let ti = br * tw.im + bi * tw.re;
        buffer.write_re(a, ar + tr);
        buffer.write_im(a, ai + ti);
        buffer.write_re(b, ar - tr);
        buffer.write_im(b, ai - ti);
    }

    #[inline(always)]
    fn combine_radix2_range_in_place<T: FftRoots<N>, B: SimdBackend<T>>(
        buffer: &mut CooleyBuffer<T, N>,
        output_start: usize,
        sub_len: usize,
        root_scale: usize,
    ) {
        const { assert!(B::LANES > 0 && B::LANES <= MAX_SIMD_LANES) };
        let lanes = B::LANES;
        let data_re = buffer.re.as_mut_ptr().cast::<T>();
        let data_im = buffer.im.as_mut_ptr().cast::<T>();
        // Bind the arrays by reference so their storage outlives the loads.
        let roots_re = &<T as FftRoots<N>>::ROOT_RE;
        let roots_im = &<T as FftRoots<N>>::ROOT_IM;
        let mut q = 0;
        while q + lanes <= sub_len {
            let zero = B::splat(T::zero());
            let (wr, raw_wi) = if root_scale == 1 {
                // SAFETY: q + lanes <= sub_len <= N, so the root loads stay in bounds.
                unsafe {
                    (
                        B::load(roots_re.as_ptr().add(q)),
                        B::load(roots_im.as_ptr().add(q)),
                    )
                }
            } else {
                let mut tw_re = [T::zero(); MAX_SIMD_LANES];
                let mut tw_im = [T::zero(); MAX_SIMD_LANES];
                let mut lane = 0;
                while lane < lanes {
                    let exponent = ((q + lane) * root_scale) % N;
                    tw_re[lane] = <T as FftRoots<N>>::ROOT_RE[exponent];
                    tw_im[lane] = <T as FftRoots<N>>::ROOT_IM[exponent];
                    lane += 1;
                }
                // SAFETY: the loop initialized all active lanes.
                unsafe { (B::load(tw_re.as_ptr()), B::load(tw_im.as_ptr())) }
            };
            let wi = if INVERSE {
                raw_wi
            } else {
                B::sub(zero, raw_wi)
            };
            let a = output_start + q;
            let b = a + sub_len;
            // SAFETY: each input pair is loaded before either destination is overwritten.
            unsafe {
                let ar = B::load(data_re.add(a));
                let ai = B::load(data_im.add(a));
                let br = B::load(data_re.add(b));
                let bi = B::load(data_im.add(b));
                let tr = B::mul_add(br, wr, B::mul(bi, B::sub(zero, wi)));
                let ti = B::mul_add(bi, wr, B::mul(br, wi));
                B::store(data_re.add(a), B::add(ar, tr));
                B::store(data_im.add(a), B::add(ai, ti));
                B::store(data_re.add(b), B::sub(ar, tr));
                B::store(data_im.add(b), B::sub(ai, ti));
            }
            q += lanes;
        }
        while q < sub_len {
            Self::combine_radix2_in_place(buffer, output_start, q, sub_len, root_scale);
            q += 1;
        }
    }

    #[inline(always)]
    fn combine_radix3_in_place<T: FftRoots<N>>(
        buffer: &mut CooleyBuffer<T, N>,
        output_start: usize,
        q: usize,
        sub_len: usize,
        root_scale: usize,
    ) {
        let i0 = output_start + q;
        let i1 = i0 + sub_len;
        let i2 = i1 + sub_len;
        let tw1 = scalar_twiddle::<N, INVERSE, T>(q * root_scale);
        let tw2 = scalar_twiddle::<N, INVERSE, T>(2 * q * root_scale);
        let a0r = buffer.read_re(i0);
        let a0i = buffer.read_im(i0);
        let a1r = buffer.read_re(i1);
        let a1i = buffer.read_im(i1);
        let a2r = buffer.read_re(i2);
        let a2i = buffer.read_im(i2);
        let x1r = a1r.kernel_mul_add(tw1.re, -a1i.algebraic_mul(tw1.im));
        let x1i = a1i.kernel_mul_add(tw1.re, a1r.algebraic_mul(tw1.im));
        let x2r = a2r.kernel_mul_add(tw2.re, -a2i.algebraic_mul(tw2.im));
        let x2i = a2i.kernel_mul_add(tw2.re, a2r.algebraic_mul(tw2.im));
        let sum_re = x1r.algebraic_add(x2r);
        let sum_im = x1i.algebraic_add(x2i);
        let even_re = (-sum_re).kernel_mul_add(T::HALF, a0r);
        let even_im = (-sum_im).kernel_mul_add(T::HALF, a0i);
        let direction = if INVERSE { -T::one() } else { T::one() };
        let odd_re = x1i
            .algebraic_sub(x2i)
            .algebraic_mul(T::SQRT3_OVER_2)
            .algebraic_mul(direction);
        let odd_im = x2r
            .algebraic_sub(x1r)
            .algebraic_mul(T::SQRT3_OVER_2)
            .algebraic_mul(direction);
        buffer.write_re(i0, a0r.algebraic_add(sum_re));
        buffer.write_im(i0, a0i.algebraic_add(sum_im));
        buffer.write_re(i1, even_re.algebraic_add(odd_re));
        buffer.write_im(i1, even_im.algebraic_add(odd_im));
        buffer.write_re(i2, even_re.algebraic_sub(odd_re));
        buffer.write_im(i2, even_im.algebraic_sub(odd_im));
    }

    #[inline(always)]
    fn combine_radix3_range_in_place<T: FftRoots<N>, B: SimdBackend<T>>(
        buffer: &mut CooleyBuffer<T, N>,
        output_start: usize,
        sub_len: usize,
        root_scale: usize,
    ) {
        const { assert!(B::LANES > 0 && B::LANES <= MAX_SIMD_LANES) };
        let lanes = B::LANES;
        let data_re = buffer.re.as_mut_ptr().cast::<T>();
        let data_im = buffer.im.as_mut_ptr().cast::<T>();
        let mut q = 0;
        while q + lanes <= sub_len {
            let zero = B::splat(T::zero());
            let mut tw1_re = [T::zero(); MAX_SIMD_LANES];
            let mut tw1_im = [T::zero(); MAX_SIMD_LANES];
            let mut tw2_re = [T::zero(); MAX_SIMD_LANES];
            let mut tw2_im = [T::zero(); MAX_SIMD_LANES];
            let mut lane = 0;
            while lane < lanes {
                let q_lane = q + lane;
                let e1 = (q_lane * root_scale) % N;
                let e2 = (2 * q_lane * root_scale) % N;
                tw1_re[lane] = <T as FftRoots<N>>::ROOT_RE[e1];
                tw1_im[lane] = <T as FftRoots<N>>::ROOT_IM[e1];
                tw2_re[lane] = <T as FftRoots<N>>::ROOT_RE[e2];
                tw2_im[lane] = <T as FftRoots<N>>::ROOT_IM[e2];
                lane += 1;
            }
            // SAFETY: the loop initialized all active twiddle lanes.
            let (tw1r, raw_tw1i) = unsafe { (B::load(tw1_re.as_ptr()), B::load(tw1_im.as_ptr())) };
            let (tw2r, raw_tw2i) = unsafe { (B::load(tw2_re.as_ptr()), B::load(tw2_im.as_ptr())) };
            let tw1i = if INVERSE {
                raw_tw1i
            } else {
                B::sub(zero, raw_tw1i)
            };
            let tw2i = if INVERSE {
                raw_tw2i
            } else {
                B::sub(zero, raw_tw2i)
            };
            let i0 = output_start + q;
            let i1 = i0 + sub_len;
            let i2 = i1 + sub_len;
            // SAFETY: all three row vectors are loaded before the in-place stores.
            unsafe {
                let a0r = B::load(data_re.add(i0));
                let a0i = B::load(data_im.add(i0));
                let a1r = B::load(data_re.add(i1));
                let a1i = B::load(data_im.add(i1));
                let a2r = B::load(data_re.add(i2));
                let a2i = B::load(data_im.add(i2));
                let x1r = B::mul_add(a1r, tw1r, B::mul(a1i, B::sub(zero, tw1i)));
                let x1i = B::mul_add(a1i, tw1r, B::mul(a1r, tw1i));
                let x2r = B::mul_add(a2r, tw2r, B::mul(a2i, B::sub(zero, tw2i)));
                let x2i = B::mul_add(a2i, tw2r, B::mul(a2r, tw2i));
                let sr = B::add(x1r, x2r);
                let si = B::add(x1i, x2i);
                let half = B::splat(T::HALF);
                let evenr = B::mul_add(B::sub(zero, sr), half, a0r);
                let eveni = B::mul_add(B::sub(zero, si), half, a0i);
                let scale = B::splat(T::SQRT3_OVER_2);
                let direction = B::splat(if INVERSE { -T::one() } else { T::one() });
                let oddr = B::mul(B::mul(B::sub(x1i, x2i), scale), direction);
                let oddi = B::mul(B::mul(B::sub(x2r, x1r), scale), direction);
                B::store(data_re.add(i0), B::add(a0r, sr));
                B::store(data_im.add(i0), B::add(a0i, si));
                B::store(data_re.add(i1), B::add(evenr, oddr));
                B::store(data_im.add(i1), B::add(eveni, oddi));
                B::store(data_re.add(i2), B::sub(evenr, oddr));
                B::store(data_im.add(i2), B::sub(eveni, oddi));
            }
            q += lanes;
        }
        while q < sub_len {
            Self::combine_radix3_in_place(buffer, output_start, q, sub_len, root_scale);
            q += 1;
        }
    }

    #[inline(always)]
    fn combine_radix_vector_in_place<const R: usize, T: FftRoots<N>, B: SimdBackend<T>>(
        buffer: &mut CooleyBuffer<T, N>,
        output_start: usize,
        q: usize,
        sub_len: usize,
        root_scale: usize,
    ) {
        let zero = B::splat(T::zero());
        let mut values_re = [zero; R];
        let mut values_im = [zero; R];
        let data_re = buffer.re.as_mut_ptr().cast::<T>();
        let data_im = buffer.im.as_mut_ptr().cast::<T>();
        let lanes = B::LANES;
        let mut tw_re = [T::zero(); MAX_SIMD_LANES];
        let mut tw_im = [T::zero(); MAX_SIMD_LANES];
        let mut branch = 0;
        while branch < R {
            let mut lane = 0;
            while lane < lanes {
                let exponent = (branch * (q + lane) * root_scale) % N;
                tw_re[lane] = <T as FftRoots<N>>::ROOT_RE[exponent];
                tw_im[lane] = <T as FftRoots<N>>::ROOT_IM[exponent];
                lane += 1;
            }
            // SAFETY: the loop initialized every active lane.
            let (wr, raw_wi) = unsafe { (B::load(tw_re.as_ptr()), B::load(tw_im.as_ptr())) };
            let wi = if INVERSE {
                raw_wi
            } else {
                B::sub(zero, raw_wi)
            };
            let index = output_start + branch * sub_len + q;
            // SAFETY: q + lanes <= sub_len guarantees a complete row.
            unsafe {
                let xr = B::load(data_re.add(index));
                let xi = B::load(data_im.add(index));
                values_re[branch] = B::sub(B::mul(xr, wr), B::mul(xi, wi));
                values_im[branch] = B::add(B::mul(xi, wr), B::mul(xr, wi));
            }
            branch += 1;
        }

        let half = R / 2;
        let mut dc_re = values_re[0];
        let mut dc_im = values_im[0];
        let mut pair = 0;
        while pair < half {
            dc_re = B::add(dc_re, B::add(values_re[pair + 1], values_re[R - 1 - pair]));
            dc_im = B::add(dc_im, B::add(values_im[pair + 1], values_im[R - 1 - pair]));
            pair += 1;
        }
        let out_re = buffer.re.as_mut_ptr().cast::<T>();
        let out_im = buffer.im.as_mut_ptr().cast::<T>();
        // SAFETY: all inputs for q were loaded before any output is overwritten.
        unsafe {
            B::store(out_re.add(output_start + q), dc_re);
            B::store(out_im.add(output_start + q), dc_im);
        }

        let mut k = 0;
        while k < half {
            let mut even_re = values_re[0];
            let mut even_im = values_im[0];
            let mut odd_re = zero;
            let mut odd_im = zero;
            let mut pair = 0;
            while pair < half {
                let a = pair + 1;
                let b = R - 1 - pair;
                let sum_re = B::add(values_re[a], values_re[b]);
                let sum_im = B::add(values_im[a], values_im[b]);
                let diff_re = B::sub(values_re[a], values_re[b]);
                let diff_im = B::sub(values_im[a], values_im[b]);
                let root = Roots::<R>::VALUES[((k + 1) * (pair + 1)) % R];
                let wr = B::splat(from_f64_internal::<T>(root.re));
                let wi = B::splat(from_f64_internal::<T>(root.im));
                even_re = B::mul_add(sum_re, wr, even_re);
                even_im = B::mul_add(sum_im, wr, even_im);
                odd_re = B::mul_add(diff_re, wi, odd_re);
                odd_im = B::mul_add(diff_im, wi, odd_im);
                pair += 1;
            }
            let (odd_out_re, odd_out_im) = if INVERSE {
                (B::sub(zero, odd_im), odd_re)
            } else {
                (odd_im, B::sub(zero, odd_re))
            };
            let low = output_start + q + (k + 1) * sub_len;
            let high = output_start + q + (R - 1 - k) * sub_len;
            // SAFETY: all input vectors for this q were captured above.
            unsafe {
                B::store(out_re.add(low), B::add(even_re, odd_out_re));
                B::store(out_im.add(low), B::add(even_im, odd_out_im));
                B::store(out_re.add(high), B::sub(even_re, odd_out_re));
                B::store(out_im.add(high), B::sub(even_im, odd_out_im));
            }
            k += 1;
        }
    }

    #[inline(always)]
    fn combine_radix_dynamic_in_place<T: FftRoots<N>>(
        buffer: &mut CooleyBuffer<T, N>,
        output_start: usize,
        q: usize,
        sub_len: usize,
        radix: usize,
        root_scale: usize,
    ) {
        let zero = T::zero();
        let radix_root_scale = N / radix;
        let mut result_re = [zero; MAX_LEN];
        let mut result_im = [zero; MAX_LEN];
        let mut frequency = 0;
        while frequency < radix {
            let mut sum_re = zero;
            let mut sum_im = zero;
            let mut branch = 0;
            while branch < radix {
                let index = output_start + branch * sub_len + q;
                let tw = scalar_twiddle::<N, INVERSE, T>(
                    branch * q * root_scale + branch * frequency * radix_root_scale,
                );
                let xr = buffer.read_re(index);
                let xi = buffer.read_im(index);
                sum_re = xr.mul_add(tw.re, -xi * tw.im + sum_re);
                sum_im = xi.mul_add(tw.re, xr * tw.im + sum_im);
                branch += 1;
            }
            result_re[frequency] = sum_re;
            result_im[frequency] = sum_im;
            frequency += 1;
        }
        frequency = 0;
        while frequency < radix {
            let index = output_start + q + frequency * sub_len;
            buffer.write_re(index, result_re[frequency]);
            buffer.write_im(index, result_im[frequency]);
            frequency += 1;
        }
    }

    #[inline(always)]
    fn combine_radix_range_in_place<const DEPTH: usize, T: FftRoots<N>, B: SimdBackend<T>>(
        buffer: &mut CooleyBuffer<T, N>,
        output_start: usize,
        sub_len: usize,
        radix: usize,
        root_scale: usize,
    ) {
        if sub_len == 1 {
            match radix {
                5 => Self::combine_leaf_in_place::<5, T>(buffer, output_start),
                7 => Self::combine_leaf_in_place::<7, T>(buffer, output_start),
                11 => Self::combine_leaf_in_place::<11, T>(buffer, output_start),
                13 => Self::combine_leaf_in_place::<13, T>(buffer, output_start),
                _ => {}
            }
            if matches!(radix, 5 | 7 | 11 | 13) {
                return;
            }
        }
        if sub_len == 1 && radix > 13 && radix % 2 == 1 {
            PrimeButterfly::<T, N, INVERSE, DEPTH>::combine_in_place::<B>(
                buffer,
                output_start,
                radix,
            );
            return;
        }
        let lanes = B::LANES;
        let mut q = 0;
        while q + lanes <= sub_len {
            match radix {
                5 => Self::combine_radix_vector_in_place::<5, T, B>(
                    buffer,
                    output_start,
                    q,
                    sub_len,
                    root_scale,
                ),
                7 => Self::combine_radix_vector_in_place::<7, T, B>(
                    buffer,
                    output_start,
                    q,
                    sub_len,
                    root_scale,
                ),
                11 => Self::combine_radix_vector_in_place::<11, T, B>(
                    buffer,
                    output_start,
                    q,
                    sub_len,
                    root_scale,
                ),
                13 => Self::combine_radix_vector_in_place::<13, T, B>(
                    buffer,
                    output_start,
                    q,
                    sub_len,
                    root_scale,
                ),
                _ => break,
            }
            q += lanes;
        }
        while q < sub_len {
            match radix {
                5 => Self::combine_radix_in_place::<5, T>(
                    buffer,
                    output_start,
                    q,
                    sub_len,
                    root_scale,
                ),
                7 => Self::combine_radix_in_place::<7, T>(
                    buffer,
                    output_start,
                    q,
                    sub_len,
                    root_scale,
                ),
                11 => Self::combine_radix_in_place::<11, T>(
                    buffer,
                    output_start,
                    q,
                    sub_len,
                    root_scale,
                ),
                13 => Self::combine_radix_in_place::<13, T>(
                    buffer,
                    output_start,
                    q,
                    sub_len,
                    root_scale,
                ),
                _ => Self::combine_radix_dynamic_in_place(
                    buffer,
                    output_start,
                    q,
                    sub_len,
                    radix,
                    root_scale,
                ),
            }
            q += 1;
        }
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn split<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        let mut output = CooleyBuffer::uninit();
        Self::stage0(&input, 0, 1, 0, &mut output);
        output.into_split()
    }

    cooley_stage!(stage0, stage1, 0, 1);
    cooley_stage!(
        stage1,
        stage2,
        1,
        CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[0]
    );
    cooley_stage!(
        stage2,
        stage3,
        2,
        CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[0]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[1]
    );
    cooley_stage!(
        stage3,
        stage4,
        3,
        CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[0]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[1]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[2]
    );
    cooley_stage!(
        stage4,
        stage5,
        4,
        CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[0]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[1]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[2]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[3]
    );
    cooley_stage!(
        stage5,
        stage6,
        5,
        CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[0]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[1]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[2]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[3]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[4]
    );
    cooley_stage!(
        stage6,
        stage7,
        6,
        CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[0]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[1]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[2]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[3]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[4]
            * CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[5]
    );

    #[inline]
    fn stage7<T: FftRoots<N>>(
        input: &Split<T, N>,
        input_start: usize,
        _input_stride: usize,
        output_start: usize,
        output: &mut CooleyBuffer<T, N>,
    ) {
        output.write_re(output_start, input.re[input_start]);
        output.write_im(output_start, input.im[input_start]);
    }
}

#[inline(always)]
fn rotate_odd<const INVERSE: bool, T: Float>(raw_odd: Complex<T>) -> Complex<T> {
    if INVERSE {
        Complex::new(-raw_odd.im, raw_odd.re)
    } else {
        Complex::new(raw_odd.im, -raw_odd.re)
    }
}

const fn smallest_factor(n: usize) -> usize {
    if n.is_multiple_of(2) {
        return 2;
    }
    if n.is_multiple_of(3) {
        return 3;
    }
    if n.is_multiple_of(5) {
        return 5;
    }
    let mut d = 7;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return d;
        }
        d += 2;
    }
    n
}

const fn is_prime(n: usize) -> bool {
    n >= 2 && smallest_factor(n) == n
}

// Bluestein remains available for future planner work even though the shared
// policy does not currently select it within the supported range.
#[cfg(test)]
mod bluestein_regression {
    use super::{Bluestein, Split};

    macro_rules! round_trip {
        ($test:ident, $scalar:ty, $tolerance:expr) => {
            #[test]
            fn $test() {
                const N: usize = 103;
                let mut input = Split {
                    re: [0.0 as $scalar; N],
                    im: [0.0 as $scalar; N],
                };
                for i in 0..N {
                    input.re[i] = (i % 13) as $scalar / 13.0;
                    input.im[i] = (i % 7) as $scalar / 7.0;
                }
                let recovered = Bluestein::<N, true>::split(Bluestein::<N, false>::split(input));
                for i in 0..N {
                    assert!((recovered.re[i] / N as $scalar - input.re[i]).abs() < $tolerance);
                    assert!((recovered.im[i] / N as $scalar - input.im[i]).abs() < $tolerance);
                }
            }
        };
    }

    round_trip!(f32_round_trip, f32, 1e-4);
    round_trip!(f64_round_trip, f64, 1e-10);
}

#[cfg(test)]
mod rader_planner_tests {
    use super::{supports_rader, Algorithm, FftPlan};

    #[test]
    fn interleaved_rader_scope() {
        for n in 1..=super::MAX_LEN {
            let slot = super::RADER_PLANS.slot[n];
            let packed = cfg!(any(target_arch = "x86_64", target_arch = "aarch64"))
                && matches!(n, 149 | 173);
            let eligible =
                packed || (n >= 17 && super::is_prime(n) && super::interleaved::supports(n - 1));
            assert_eq!(slot != usize::MAX, eligible);
            if eligible {
                assert_eq!(super::RADER_PLANS.inner[slot] + 1, n);
            }
            for lanes in [1, 2, 4, 8] {
                let single = super::prefer_interleaved_rader::<f32>(n, lanes);
                let double = super::prefer_interleaved_rader::<f64>(n, lanes);
                if lanes == 1 || !eligible {
                    assert!(!single && !double);
                } else if packed {
                    assert!(!single && double);
                } else {
                    assert_eq!(single, double);
                }
            }
        }
        for n in [61, 73, 109, 137, 181, 199] {
            assert!(super::prefer_interleaved_rader::<f32>(n, 4));
        }
        assert!(!super::prefer_interleaved_rader::<f64>(17, 4));
    }

    #[test]
    fn selects_smooth_prime_lengths_only() {
        for n in [
            17, 19, 23, 29, 31, 37, 41, 43, 61, 67, 71, 73, 89, 97, 101, 109, 113, 127, 151, 163,
            181, 193, 197, 199,
        ] {
            assert!(supports_rader(n), "size {n}");
        }
        for n in [1, 16, 21, 103, 107, 157] {
            assert!(!supports_rader(n), "size {n}");
        }
        macro_rules! check_large_prime {
            ($n:literal) => {
                assert!(
                    matches!(FftPlan::<$n, false>::algorithm::<f64>(), Algorithm::Rader),
                    "f64 size {}",
                    $n
                );
                assert!(
                    !matches!(FftPlan::<$n, true>::algorithm::<f32>(), Algorithm::Rader),
                    "f32 size {}",
                    $n
                );
            };
        }
        check_large_prime!(163);
        check_large_prime!(181);
        check_large_prime!(193);
        check_large_prime!(197);
        check_large_prime!(199);

        assert!(!matches!(
            FftPlan::<109, false>::algorithm::<f64>(),
            Algorithm::Rader
        ));
        assert!(matches!(
            FftPlan::<103, false>::algorithm::<f32>(),
            Algorithm::OddButterfly
        ));
    }
}

#[cfg(test)]
mod planner_tests {
    #[test]
    fn prime_coefficients_cover_each_pair_and_keep_vector_loads_contiguous() {
        use super::{FftRoots, PrimeButterfly, SimdBackend, MAX_FACTORS, MAX_ODD_HALF};

        fn check<T: FftRoots<N>, const N: usize>() {
            let half = N / 2;
            let lanes = T::Simd::LANES;
            let mut seen = [false; MAX_ODD_HALF * MAX_ODD_HALF];
            for pair in 0..half {
                let offset = |k| PrimeButterfly::<T, N, false, MAX_FACTORS>::offset(pair, k);
                for k in 0..half {
                    let i = offset(k);
                    assert!(i < half * half && !seen[i]);
                    seen[i] = true;
                    let start = k / (2 * lanes) * (2 * lanes);
                    assert_eq!(i, offset(start) + (k - start));
                }
            }
        }
        // Include a short tail and a complete final vector group.
        check::<f32, 167>();
        check::<f64, 167>();
        check::<f32, 97>();
        check::<f64, 97>();
    }

    #[test]
    fn standalone_inverse_scope() {
        use super::FftPlan;
        let enabled = !cfg!(feature = "planner-audit-legacy-inverse");
        let x86 = enabled && cfg!(target_arch = "x86_64");
        let arm = enabled
            && cfg!(all(
                target_arch = "aarch64",
                any(target_os = "macos", target_os = "linux")
            ));
        fn check<const N: usize>(single: bool, double: bool) {
            assert!(!FftPlan::<N, false>::swap_inverse_pairs::<f32>());
            assert!(!FftPlan::<N, false>::swap_inverse_pairs::<f64>());
            assert_eq!(FftPlan::<N, true>::swap_inverse_pairs::<f32>(), single);
            assert_eq!(FftPlan::<N, true>::swap_inverse_pairs::<f64>(), double);
        }
        check::<3>(arm, x86);
        check::<5>(arm, false);
        check::<7>(arm, false);
        check::<9>(arm || x86, arm || x86);
        check::<11>(x86, x86);
        check::<13>(x86, false);
        check::<17>(false, false);
    }

    #[test]
    fn standalone_row_scope() {
        use super::FftPlan;
        let enabled = !cfg!(feature = "planner-audit-legacy-small");
        let linux_arm = cfg!(all(target_arch = "aarch64", target_os = "linux"));
        let apple = cfg!(all(target_arch = "aarch64", target_os = "macos"));
        let inverse = enabled && (cfg!(target_arch = "x86_64") || linux_arm || apple);
        assert_eq!(
            FftPlan::<5, false>::direct_row::<f32>(),
            cfg!(target_arch = "x86_64")
        );
        assert_eq!(FftPlan::<5, true>::direct_row::<f64>(), inverse);
        assert_eq!(FftPlan::<5, false>::direct_row::<f64>(), enabled && apple);
        assert_eq!(FftPlan::<7, true>::direct_row::<f64>(), inverse);
        assert_eq!(
            FftPlan::<7, false>::direct_row::<f64>(),
            enabled && (linux_arm || apple)
        );
        assert!(FftPlan::<6, true>::direct_row::<f32>());
        assert!(FftPlan::<6, false>::direct_row::<f64>());
        assert!(!FftPlan::<7, false>::direct_row::<f32>());
        fn check<const N: usize>(expected: bool) {
            assert_eq!(FftPlan::<N, false>::direct_row::<f32>(), expected);
            assert_eq!(FftPlan::<N, true>::direct_row::<f32>(), expected);
            assert_eq!(FftPlan::<N, false>::direct_row::<f64>(), expected);
            assert_eq!(FftPlan::<N, true>::direct_row::<f64>(), expected);
        }
        let unfused_x86 = cfg!(all(target_arch = "x86_64", not(target_feature = "fma")));
        check::<9>(unfused_x86);
        check::<11>(unfused_x86);
        check::<13>(false);
    }

    #[test]
    fn default_factor_order_is_unchanged() {
        let plan = super::CooleyTukey::<192, false>::FACTORIZATION;
        assert_eq!(&plan.factors[..plan.len], &[2, 2, 2, 2, 2, 2, 3]);
    }
}
