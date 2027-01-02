//! The native registers.
//!
//! Arithmetic, transposes and `splat` are intrinsics, because LLVM generates much
//! slower code for them from plain arrays. Single shuffles go through `pick`.
use super::Vector;
use crate::{Complex, FftScalar};
use core::array::from_fn;
use core::ops::{Add, Mul, Sub};

macro_rules! operator {
    ($name:ident, $trait:ident, $method:ident, $intrinsic:ident) => {
        impl $trait for $name {
            type Output = Self;
            #[inline(always)]
            fn $method(self, rhs: Self) -> Self {
                // SAFETY: The type only exists on targets with its registers.
                Self(unsafe { $intrinsic(self.0, rhs.0) })
            }
        }
    };
}

macro_rules! vector {
    (
        $name:ident: $scalar:ty, $lanes:tt, $register:ty, narrow $narrow:ty,
        $add:ident, $sub:ident, $mul:ident, $splat:ident,
        splat_sample $splat_sample:expr,
        xor $xor:expr,
        interleave $low:ident $high:ident,
        mul_add $mul_add:expr,
        neg_mul_add $neg_mul_add:expr,
        transpose $transpose:expr,
        transpose_samples $samples:expr
        $(, pair_halves $low_half:expr, $high_half:expr)?
    ) => {
        #[derive(Copy, Clone)]
        #[repr(transparent)]
        pub struct $name($register);

        operator!($name, Add, add, $add);
        operator!($name, Sub, sub, $sub);
        operator!($name, Mul, mul, $mul);

        impl $name {
            #[inline(always)]
            fn new(lanes: [$scalar; $lanes]) -> Self {
                // SAFETY: The register holds exactly these scalars.
                Self(unsafe { core::mem::transmute::<[$scalar; $lanes], $register>(lanes) })
            }
            #[inline(always)]
            fn lanes(self) -> [$scalar; $lanes] {
                // SAFETY: As above.
                unsafe { core::mem::transmute::<$register, [$scalar; $lanes]>(self.0) }
            }
            $(
            /// Pair the low and high 128-bit halves of two AVX registers.
            #[inline(always)]
            fn pair_halves(self, other: Self) -> (Self, Self) {
                // SAFETY: As for `mul_add`.
                unsafe { (Self($low_half(self.0, other.0)), Self($high_half(self.0, other.0))) }
            })?
        }

        impl Vector<$scalar> for $name {
            const LANES: usize = $lanes;
            type Narrow = $narrow;

            #[inline(always)]
            fn load(input: &[$scalar]) -> Self {
                Self::new(*input.first_chunk().unwrap())
            }
            #[inline(always)]
            fn store(output: &mut [$scalar], value: Self) {
                *output.first_chunk_mut().unwrap() = value.lanes();
            }
            #[inline(always)]
            fn store_uninit(output: &mut [core::mem::MaybeUninit<$scalar>], value: Self) {
                output[..$lanes].write_copy_of_slice(&value.lanes());
            }
            #[inline(always)]
            fn splat(value: $scalar) -> Self {
                // SAFETY: As for `mul_add`.
                Self(unsafe { $splat(value) })
            }
            #[inline(always)]
            fn splat_sample(value: &Complex<$scalar>) -> Self {
                // SAFETY: The closures read one sample, at any alignment.
                Self(unsafe { $splat_sample(core::ptr::from_ref(value)) })
            }
            #[inline(always)]
            fn first_sample(self) -> Complex<$scalar> {
                let lanes = self.lanes();
                Complex::new(lanes[0], lanes[1])
            }
            #[inline(always)]
            fn mul_add(self, b: Self, c: Self) -> Self {
                // SAFETY: The type only exists on targets with its registers,
                // and X86_FMA requires FMA.
                Self(unsafe { $mul_add(self.0, b.0, c.0) })
            }
            #[inline(always)]
            fn neg_mul_add(self, b: Self, c: Self) -> Self {
                // SAFETY: As for `mul_add`.
                Self(unsafe { $neg_mul_add(self.0, b.0, c.0) })
            }
            #[inline(always)]
            fn negate_alternate<const EVEN: bool>(self) -> Self {
                let sign = |i: usize| if i.is_multiple_of(2) == EVEN { -0.0 } else { 0.0 };
                let signs = Self::new(from_fn(sign));
                // SAFETY: As for `mul_add`.
                Self(unsafe { $xor(self.0, signs.0) })
            }
            #[inline(always)]
            fn pick(self, other: Self, from: impl Fn(usize) -> usize) -> Self {
                let (a, b) = (self.lanes(), other.lanes());
                let lane = |from: usize| {
                    if from < $lanes {
                        a[from]
                    } else {
                        b[from - $lanes]
                    }
                };
                Self::new(from_fn(|i| lane(from(i))))
            }
            #[inline(always)]
            fn interleave(self, other: Self) -> (Self, Self) {
                // SAFETY: As for `mul_add`.
                unsafe { (Self($low(self.0, other.0)), Self($high(self.0, other.0))) }
            }
            #[inline(always)]
            fn transpose<const R: usize>(rows: [Self; R]) -> [Self; R] {
                let rows = rows.first_chunk().expect("one row per lane");
                *$transpose(*rows).first_chunk().unwrap()
            }
            #[inline(always)]
            fn transpose_samples<const R: usize>(rows: [Self; R]) -> [Self; R] {
                let rows = rows.first_chunk().expect("one row per sample");
                *$samples(*rows).first_chunk().unwrap()
            }
        }
    };
}

// AVX first pairs the 128-bit halves, which leaves one smaller square in each.
#[inline(always)]
fn square2<T: FftScalar, V: Vector<T>>([a, b]: [V; 2]) -> [V; 2] {
    let (a, b) = a.interleave(b);
    [a, b]
}
#[inline(always)]
fn square4<T: FftScalar, V: Vector<T>>([a, b, c, d]: [V; 4]) -> [V; 4] {
    let (ac_low, ac_high) = a.interleave(c);
    let (bd_low, bd_high) = b.interleave(d);
    let (a, b) = ac_low.interleave(bd_low);
    let (c, d) = ac_high.interleave(bd_high);
    [a, b, c, d]
}

#[inline(always)]
fn samples2<V: Vector<f32>>([a, b]: [V; 2]) -> [V; 2] {
    [
        a.pick(b, |i| if i < 2 { i } else { i + 2 }),
        a.pick(b, |i| if i < 2 { i + 2 } else { i + 4 }),
    ]
}

#[cfg(target_arch = "aarch64")]
mod neon {
    use super::*;
    use core::arch::aarch64::*;

    vector!(F32: f32, 4, float32x4_t, narrow Self,
        vaddq_f32, vsubq_f32, vmulq_f32, vdupq_n_f32,
        splat_sample |x: *const Complex<f32>| vreinterpretq_f32_u64(vdupq_n_u64(x.cast::<u64>().read_unaligned())),
        xor |a, b| vreinterpretq_f32_u32(veorq_u32(vreinterpretq_u32_f32(a), vreinterpretq_u32_f32(b))),
        interleave vzip1q_f32 vzip2q_f32,
        mul_add |a, b, c| vfmaq_f32(c, a, b),
        neg_mul_add |a, b, c| vfmsq_f32(c, a, b),
        transpose square4,
        transpose_samples samples2);
    vector!(F64: f64, 2, float64x2_t, narrow Self,
        vaddq_f64, vsubq_f64, vmulq_f64, vdupq_n_f64,
        splat_sample |x: *const Complex<f64>| vld1q_f64(x.cast()),
        xor |a, b| vreinterpretq_f64_u64(veorq_u64(vreinterpretq_u64_f64(a), vreinterpretq_u64_f64(b))),
        interleave vzip1q_f64 vzip2q_f64,
        mul_add |a, b, c| vfmaq_f64(c, a, b),
        neg_mul_add |a, b, c| vfmsq_f64(c, a, b),
        transpose square2,
        transpose_samples |rows: [Self; 1]| rows);
}

#[cfg(target_arch = "x86_64")]
macro_rules! x86_mul_add {
    ($add:ident, $mul:ident, $fused:ident) => {
        |a, b, c| {
            if crate::simd::X86_FMA {
                $fused(a, b, c)
            } else {
                $add(c, $mul(a, b))
            }
        }
    };
}

#[cfg(target_arch = "x86_64")]
mod sse2 {
    use super::*;
    use core::arch::x86_64::*;

    vector!(F32: f32, 4, __m128, narrow Self,
        _mm_add_ps, _mm_sub_ps, _mm_mul_ps, _mm_set1_ps,
        splat_sample |x: *const Complex<f32>| _mm_castpd_ps(_mm_set1_pd(x.cast::<f64>().read_unaligned())),
        xor _mm_xor_ps,
        interleave _mm_unpacklo_ps _mm_unpackhi_ps,
        mul_add x86_mul_add!(_mm_add_ps, _mm_mul_ps, _mm_fmadd_ps),
        neg_mul_add x86_mul_add!(_mm_sub_ps, _mm_mul_ps, _mm_fnmadd_ps),
        transpose square4,
        transpose_samples samples2);
    vector!(F64: f64, 2, __m128d, narrow Self,
        _mm_add_pd, _mm_sub_pd, _mm_mul_pd, _mm_set1_pd,
        splat_sample |x: *const Complex<f64>| _mm_loadu_pd(x.cast()),
        xor _mm_xor_pd,
        interleave _mm_unpacklo_pd _mm_unpackhi_pd,
        mul_add x86_mul_add!(_mm_add_pd, _mm_mul_pd, _mm_fmadd_pd),
        neg_mul_add x86_mul_add!(_mm_sub_pd, _mm_mul_pd, _mm_fnmadd_pd),
        transpose square2,
        transpose_samples |rows: [Self; 1]| rows);
}

#[cfg(all(target_arch = "x86_64", target_feature = "avx"))]
// AVX-512 only uses F32.
#[cfg_attr(target_feature = "avx512f", allow(dead_code))]
mod avx {
    use super::{sse2, *};
    use core::arch::x86_64::*;

    vector!(F32: f32, 8, __m256, narrow sse2::F32,
        _mm256_add_ps, _mm256_sub_ps, _mm256_mul_ps, _mm256_set1_ps,
        splat_sample |x: *const Complex<f32>| _mm256_castpd_ps(_mm256_set1_pd(x.cast::<f64>().read_unaligned())),
        xor _mm256_xor_ps,
        interleave _mm256_unpacklo_ps _mm256_unpackhi_ps,
        mul_add x86_mul_add!(_mm256_add_ps, _mm256_mul_ps, _mm256_fmadd_ps),
        neg_mul_add x86_mul_add!(_mm256_sub_ps, _mm256_mul_ps, _mm256_fnmadd_ps),
        transpose transpose8,
        transpose_samples transpose_samples4,
        pair_halves _mm256_permute2f128_ps::<0x20>, _mm256_permute2f128_ps::<0x31>);
    vector!(F64: f64, 4, __m256d, narrow sse2::F64,
        _mm256_add_pd, _mm256_sub_pd, _mm256_mul_pd, _mm256_set1_pd,
        splat_sample |x: *const Complex<f64>| {
            let pair = _mm_loadu_pd(x.cast());
            _mm256_set_m128d(pair, pair)
        },
        xor _mm256_xor_pd,
        interleave _mm256_unpacklo_pd _mm256_unpackhi_pd,
        mul_add x86_mul_add!(_mm256_add_pd, _mm256_mul_pd, _mm256_fmadd_pd),
        neg_mul_add x86_mul_add!(_mm256_sub_pd, _mm256_mul_pd, _mm256_fnmadd_pd),
        transpose transpose4,
        transpose_samples square_of_halves,
        pair_halves _mm256_permute2f128_pd::<0x20>, _mm256_permute2f128_pd::<0x31>);

    #[inline(always)]
    fn transpose8([a, b, c, d, e, f, g, h]: [F32; 8]) -> [F32; 8] {
        let (a, e) = a.pair_halves(e);
        let (b, f) = b.pair_halves(f);
        let (c, g) = c.pair_halves(g);
        let (d, h) = d.pair_halves(h);
        let [a, b, c, d] = square4([a, b, c, d]);
        let [e, f, g, h] = square4([e, f, g, h]);
        [a, b, c, d, e, f, g, h]
    }

    #[inline(always)]
    fn transpose4([a, b, c, d]: [F64; 4]) -> [F64; 4] {
        let (a, c) = a.pair_halves(c);
        let (b, d) = b.pair_halves(d);
        let [a, b] = square2([a, b]);
        let [c, d] = square2([c, d]);
        [a, b, c, d]
    }

    #[inline(always)]
    fn transpose_samples4([a, b, c, d]: [F32; 4]) -> [F32; 4] {
        // SAFETY: The types only exist with AVX.
        let pair = |a: F32, b: F32| unsafe {
            [
                F32(_mm256_shuffle_ps::<0x44>(a.0, b.0)),
                F32(_mm256_shuffle_ps::<0xee>(a.0, b.0)),
            ]
        };
        let (a, c) = a.pair_halves(c);
        let (b, d) = b.pair_halves(d);
        let ([a, b], [c, d]) = (pair(a, b), pair(c, d));
        [a, b, c, d]
    }

    #[inline(always)]
    fn square_of_halves([a, b]: [F64; 2]) -> [F64; 2] {
        let (a, b) = a.pair_halves(b);
        [a, b]
    }
}

#[cfg(all(
    target_arch = "x86_64",
    target_feature = "avx",
    not(target_feature = "avx512f")
))]
pub(crate) use avx::{F32, F64};
#[cfg(target_arch = "aarch64")]
pub(crate) use neon::{F32, F64};
#[cfg(all(target_arch = "x86_64", not(target_feature = "avx")))]
pub(crate) use sse2::{F32, F64};

#[cfg(all(target_arch = "x86_64", target_feature = "avx512f"))]
pub(crate) use avx::F32 as CompactF32;
#[cfg(all(target_arch = "x86_64", target_feature = "avx512f"))]
pub(crate) use avx512::{F32, F64};

#[cfg(all(target_arch = "x86_64", target_feature = "avx512f"))]
mod avx512 {
    use super::{sse2, *};
    use core::arch::x86_64::*;

    // Keep Narrow at 128 bits for the two-sample tail of Rader's product.
    // Floating-point XOR needs AVX-512DQ. Integer XOR only needs AVX-512F.
    vector!(F32: f32, 16, __m512, narrow sse2::F32,
        _mm512_add_ps, _mm512_sub_ps, _mm512_mul_ps, _mm512_set1_ps,
        splat_sample |x: *const Complex<f32>| _mm512_castpd_ps(_mm512_set1_pd(x.cast::<f64>().read_unaligned())),
        xor |a,b| _mm512_castsi512_ps(_mm512_xor_si512(_mm512_castps_si512(a), _mm512_castps_si512(b))),
        interleave _mm512_unpacklo_ps _mm512_unpackhi_ps,
        mul_add _mm512_fmadd_ps,
        neg_mul_add _mm512_fnmadd_ps,
        transpose transpose16,
        transpose_samples samples8);
    vector!(F64: f64, 8, __m512d, narrow sse2::F64,
        _mm512_add_pd, _mm512_sub_pd, _mm512_mul_pd, _mm512_set1_pd,
        splat_sample |x: *const Complex<f64>| _mm512_castsi512_pd(_mm512_broadcast_i32x4(_mm_loadu_si128(x.cast()))),
        xor |a,b| _mm512_castsi512_pd(_mm512_xor_si512(_mm512_castpd_si512(a), _mm512_castpd_si512(b))),
        interleave _mm512_unpacklo_pd _mm512_unpackhi_pd,
        mul_add _mm512_fmadd_pd,
        neg_mul_add _mm512_fnmadd_pd,
        transpose transpose8,
        transpose_samples quarters);

    // Transpose a 4x4 matrix of 128-bit chunks. Each shuffle takes two
    // chunks from each input, in the order selected by its immediate.
    #[inline(always)]
    fn quarters([a, b, c, d]: [F64; 4]) -> [F64; 4] {
        // SAFETY: This module requires AVX-512F.
        unsafe {
            let ab = _mm512_shuffle_f64x2::<0x44>(a.0, b.0);
            let cd = _mm512_shuffle_f64x2::<0x44>(c.0, d.0);
            let ab_high = _mm512_shuffle_f64x2::<0xee>(a.0, b.0);
            let cd_high = _mm512_shuffle_f64x2::<0xee>(c.0, d.0);
            [
                F64(_mm512_shuffle_f64x2::<0x88>(ab, cd)),
                F64(_mm512_shuffle_f64x2::<0xdd>(ab, cd)),
                F64(_mm512_shuffle_f64x2::<0x88>(ab_high, cd_high)),
                F64(_mm512_shuffle_f64x2::<0xdd>(ab_high, cd_high)),
            ]
        }
    }

    #[inline(always)]
    fn transpose8(mut rows: [F64; 8]) -> [F64; 8] {
        for i in 0..2 {
            [rows[i], rows[i + 2], rows[i + 4], rows[i + 6]] =
                quarters([rows[i], rows[i + 2], rows[i + 4], rows[i + 6]]);
        }
        rows.as_chunks_mut::<2>()
            .0
            .iter_mut()
            .for_each(|r| *r = square2(*r));
        rows
    }

    #[inline(always)]
    fn samples8(rows: [F32; 8]) -> [F32; 8] {
        // SAFETY: Each complex f32 pair occupies one 64-bit lane.
        unsafe {
            transpose8(rows.map(|v| F64(_mm512_castps_pd(v.0)))).map(|v| F32(_mm512_castpd_ps(v.0)))
        }
    }

    #[inline(always)]
    fn transpose16(mut rows: [F32; 16]) -> [F32; 16] {
        for i in 0..4 {
            let group = [rows[i], rows[i + 4], rows[i + 8], rows[i + 12]];
            // SAFETY: The casts preserve each 128-bit chunk.
            [rows[i], rows[i + 4], rows[i + 8], rows[i + 12]] = unsafe {
                quarters(group.map(|v| F64(_mm512_castps_pd(v.0))))
                    .map(|v| F32(_mm512_castpd_ps(v.0)))
            };
        }
        rows.as_chunks_mut::<4>()
            .0
            .iter_mut()
            .for_each(|r| *r = square4(*r));
        rows
    }
}
