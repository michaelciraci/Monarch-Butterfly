use core::any::TypeId;
use core::mem::MaybeUninit;
use num_complex::Complex;
use num_traits::{Float, FloatConst};
use wide::f32x4;

const MAX_LEN: usize = 16;

#[inline(always)]
fn load4(slice: &[f32], offset: usize) -> f32x4 {
    f32x4::new([
        slice[offset],
        slice[offset + 1],
        slice[offset + 2],
        slice[offset + 3],
    ])
}

#[inline(always)]
fn store4(slice: &mut [f32], offset: usize, v: f32x4) {
    let arr: [f32; 4] = v.into();
    slice[offset] = arr[0];
    slice[offset + 1] = arr[1];
    slice[offset + 2] = arr[2];
    slice[offset + 3] = arr[3];
}

#[inline(always)]
fn fft2_x4(a_re: f32x4, a_im: f32x4, b_re: f32x4, b_im: f32x4) -> (f32x4, f32x4, f32x4, f32x4) {
    (a_re + b_re, a_im + b_im, a_re - b_re, a_im - b_im)
}

/// Computes a 4-point complex transform across 4 independent signals in parallel lanes.
/// Input lanes `0..4` hold four separate 4-element sequences' elements at index `0, 1, 2, 3`.
#[inline(always)]
fn fft4_lanes<const INVERSE: bool>(
    x0_re: f32x4,
    x0_im: f32x4,
    x1_re: f32x4,
    x1_im: f32x4,
    x2_re: f32x4,
    x2_im: f32x4,
    x3_re: f32x4,
    x3_im: f32x4,
) -> [(f32x4, f32x4); 4] {
    // Stage 1: pairs (x0, x2) and (x1, x3)
    let (a_re, a_im, b_re, b_im) = fft2_x4(x0_re, x0_im, x2_re, x2_im);
    let (c_re, c_im, d_re, d_im) = fft2_x4(x1_re, x1_im, x3_re, x3_im);

    // Multiply d by (-i) for forward or (+i) for inverse:
    // forward (-i): (d_re + i*d_im) * (-i) = (d_im, -d_re)
    // inverse (+i): (d_re + i*d_im) * (+i) = (-d_im, d_re)
    let (td_re, td_im) = if INVERSE {
        (-d_im, d_re)
    } else {
        (d_im, -d_re)
    };

    [
        (a_re + c_re, a_im + c_im),
        (b_re + td_re, b_im + td_im),
        (a_re - c_re, a_im - c_im),
        (b_re - td_re, b_im - td_im),
    ]
}

const fn twiddle16_pair<const INVERSE: bool>(base: usize) -> ([f32; 4], [f32; 4]) {
    let sign = if INVERSE { 1.0f64 } else { -1.0f64 };
    let mut re = [1.0f32; 4];
    let mut im = [0.0f32; 4];
    let mut lane = 0;
    while lane < 4 {
        let k = base + lane;
        if k > 0 {
            let angle = core::f64::consts::TAU * (k as f64) / 16.0;
            re[lane] = trig_const::cos(angle) as f32;
            im[lane] = (sign * trig_const::sin(angle)) as f32;
        }
        lane += 1;
    }
    (re, im)
}

#[inline(always)]
fn twiddle16_chunk<const INVERSE: bool>(base: usize) -> (f32x4, f32x4) {
    let (re, im) = if base == 0 {
        twiddle16_pair::<INVERSE>(0)
    } else {
        twiddle16_pair::<INVERSE>(4)
    };
    (f32x4::new(re), f32x4::new(im))
}

/// Computes a 16-point `f32` FFT on split `re` and `im` arrays of length 16.
pub fn fft16_split_wide<const INVERSE: bool>(
    in_re: &[f32; 16],
    in_im: &[f32; 16],
) -> ([f32; 16], [f32; 16]) {
    let mut rows_re = [[0.0f32; 8]; 2];
    let mut rows_im = [[0.0f32; 8]; 2];

    let sign_im = if INVERSE { 1.0f32 } else { -1.0f32 };
    let inv_sqrt2 = core::f32::consts::FRAC_1_SQRT_2;
    let w8_re = f32x4::new([1.0, inv_sqrt2, 0.0, -inv_sqrt2]);
    let w8_im = f32x4::new([0.0, sign_im * inv_sqrt2, sign_im, sign_im * inv_sqrt2]);

    let mut row = 0;
    while row < 2 {
        let g_re = [
            in_re[row],
            in_re[row + 2],
            in_re[row + 4],
            in_re[row + 6],
            in_re[row + 8],
            in_re[row + 10],
            in_re[row + 12],
            in_re[row + 14],
        ];
        let g_im = [
            in_im[row],
            in_im[row + 2],
            in_im[row + 4],
            in_im[row + 6],
            in_im[row + 8],
            in_im[row + 10],
            in_im[row + 12],
            in_im[row + 14],
        ];

        // lane 0 -> [g[0], g[2], g[4], g[6]] (even 4-point DFT)
        // lane 1 -> [g[1], g[3], g[5], g[7]] (odd  4-point DFT)
        let dft4 = fft4_lanes::<INVERSE>(
            f32x4::new([g_re[0], g_re[1], 0.0, 0.0]),
            f32x4::new([g_im[0], g_im[1], 0.0, 0.0]),
            f32x4::new([g_re[2], g_re[3], 0.0, 0.0]),
            f32x4::new([g_im[2], g_im[3], 0.0, 0.0]),
            f32x4::new([g_re[4], g_re[5], 0.0, 0.0]),
            f32x4::new([g_im[4], g_im[5], 0.0, 0.0]),
            f32x4::new([g_re[6], g_re[7], 0.0, 0.0]),
            f32x4::new([g_im[6], g_im[7], 0.0, 0.0]),
        );

        let r0: [f32; 4] = dft4[0].0.into();
        let i0: [f32; 4] = dft4[0].1.into();
        let r1: [f32; 4] = dft4[1].0.into();
        let i1: [f32; 4] = dft4[1].1.into();
        let r2: [f32; 4] = dft4[2].0.into();
        let i2: [f32; 4] = dft4[2].1.into();
        let r3: [f32; 4] = dft4[3].0.into();
        let i3: [f32; 4] = dft4[3].1.into();

        let even4_re = f32x4::new([r0[0], r1[0], r2[0], r3[0]]);
        let even4_im = f32x4::new([i0[0], i1[0], i2[0], i3[0]]);
        let odd4_re = f32x4::new([r0[1], r1[1], r2[1], r3[1]]);
        let odd4_im = f32x4::new([i0[1], i1[1], i2[1], i3[1]]);

        let tw_re = odd4_re * w8_re - odd4_im * w8_im;
        let tw_im = odd4_re * w8_im + odd4_im * w8_re;

        store4(&mut rows_re[row], 0, even4_re + tw_re);
        store4(&mut rows_im[row], 0, even4_im + tw_im);
        store4(&mut rows_re[row], 4, even4_re - tw_re);
        store4(&mut rows_im[row], 4, even4_im - tw_im);

        row += 1;
    }

    let mut out_re = [0.0f32; 16];
    let mut out_im = [0.0f32; 16];

    let mut chunk = 0;
    while chunk < 2 {
        let base = chunk * 4;

        let r0_re = load4(&rows_re[0], base);
        let r0_im = load4(&rows_im[0], base);
        let a1_re = load4(&rows_re[1], base);
        let a1_im = load4(&rows_im[1], base);

        let (w_re, w_im) = twiddle16_chunk::<INVERSE>(base);
        let t1_re = a1_re * w_re - a1_im * w_im;
        let t1_im = a1_re * w_im + a1_im * w_re;

        let (c0_re, c0_im, c1_re, c1_im) = fft2_x4(r0_re, r0_im, t1_re, t1_im);
        let c0r: [f32; 4] = c0_re.into();
        let c0i: [f32; 4] = c0_im.into();
        let c1r: [f32; 4] = c1_re.into();
        let c1i: [f32; 4] = c1_im.into();

        let mut l = 0;
        while l < 4 {
            let k = base + l;
            out_re[k] = c0r[l];
            out_im[k] = c0i[l];
            out_re[8 + k] = c1r[l];
            out_im[8 + k] = c1i[l];
            l += 1;
        }

        chunk += 1;
    }

    (out_re, out_im)
}

/// Returns the forward FFT of exactly `N` samples, where `1 <= N <= 16`.
///
/// # Panics
/// Panics if `N` is outside the supported range or the input length is not `N`.
pub fn fft<const N: usize, T: Float + FloatConst + 'static, A: AsRef<[Complex<T>]>>(
    input: A,
) -> [Complex<T>; N] {
    const {
        assert!(
            N >= 1 && N <= MAX_LEN,
            "FFT size must be between 1 and MAX_LEN"
        );
    }
    transform::<N, false, T>(input.as_ref())
}

/// Returns the unnormalized inverse FFT of exactly `N` samples, where `1 <= N <= 16`.
///
/// # Panics
/// Panics if `N` is outside the supported range or the input length is not `N`.
pub fn ifft<const N: usize, T: Float + FloatConst + 'static, A: AsRef<[Complex<T>]>>(
    input: A,
) -> [Complex<T>; N] {
    const {
        assert!(
            N >= 1 && N <= MAX_LEN,
            "FFT size must be between 1 and MAX_LEN"
        );
    }
    transform::<N, true, T>(input.as_ref())
}

#[inline]
fn transform_array<const N: usize, const INVERSE: bool, T: Float + FloatConst + 'static>(
    input: [Complex<T>; N],
) -> [Complex<T>; N] {
    match N {
        1 => adapt(fft1(adapt(input))),
        2 => adapt(fft2(adapt(input))),
        3 => adapt(prime::<3, 1, INVERSE, T>(adapt(input))),
        4 => adapt(compose::<4, 2, 2, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<2, INVERSE, T>,
        )),
        5 => adapt(prime::<5, 2, INVERSE, T>(adapt(input))),
        6 => adapt(compose::<6, 2, 3, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<3, INVERSE, T>,
        )),
        7 => adapt(prime::<7, 3, INVERSE, T>(adapt(input))),
        8 => adapt(compose::<8, 2, 4, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<4, INVERSE, T>,
        )),
        9 => adapt(compose::<9, 3, 3, INVERSE, T>(
            adapt(input),
            transform_array::<3, INVERSE, T>,
            transform_array::<3, INVERSE, T>,
        )),
        10 => adapt(compose::<10, 2, 5, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<5, INVERSE, T>,
        )),
        11 => adapt(prime::<11, 5, INVERSE, T>(adapt(input))),
        12 => adapt(compose::<12, 2, 6, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<6, INVERSE, T>,
        )),
        13 => adapt(prime::<13, 6, INVERSE, T>(adapt(input))),
        14 => adapt(compose::<14, 2, 7, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<7, INVERSE, T>,
        )),
        15 => adapt(compose::<15, 3, 5, INVERSE, T>(
            adapt(input),
            transform_array::<3, INVERSE, T>,
            transform_array::<5, INVERSE, T>,
        )),
        16 => adapt(compose::<16, 2, 8, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<8, INVERSE, T>,
        )),
        _ => unreachable!(),
    }
}

// Each match arm supplies concrete sizes. `adapt` converts that arm's result
// back to the public return type; validation ensures N is the selected size.
#[inline(always)]
fn transform<const N: usize, const INVERSE: bool, T: Float + FloatConst + 'static>(
    input: &[Complex<T>],
) -> [Complex<T>; N] {
    const {
        assert!(
            N >= 1 && N <= MAX_LEN,
            "FFT size must be between 1 and MAX_LEN"
        );
    }
    assert_eq!(input.len(), N, "input length must match FFT size");

    if N == 16 && TypeId::of::<T>() == TypeId::of::<f32>() {
        let src: &[Complex<f32>; 16] =
            // SAFETY: Checked that `T` is `f32`, so `&[Complex<T>]` of length 16 has identical layout to `&[Complex<f32>; 16]`.
            unsafe { &*(input.as_ptr() as *const [Complex<f32>; 16]) };
        let mut in_re = [0.0f32; 16];
        let mut in_im = [0.0f32; 16];
        let mut i = 0;
        while i < 16 {
            in_re[i] = src[i].re;
            in_im[i] = src[i].im;
            i += 1;
        }

        let (out_re, out_im) = fft16_split_wide::<INVERSE>(&in_re, &in_im);
        let mut out_uninit: [MaybeUninit<Complex<f32>>; 16] =
            [const { MaybeUninit::uninit() }; 16];
        let mut k = 0;
        while k < 16 {
            out_uninit[k].write(Complex::new(out_re[k], out_im[k]));
            k += 1;
        }
        // SAFETY: All 16 elements of `out_uninit` have been initialized.
        let out_f32: [Complex<f32>; 16] = unsafe { core::mem::transmute(out_uninit) };
        // SAFETY: Checked that `T` is `f32`, so `[Complex<f32>; 16]` has identical layout to `[Complex<T>; N]` for `N == 16`.
        return unsafe { core::mem::transmute_copy(&out_f32) };
    }

    let array: [Complex<T>; N] = core::array::from_fn(|i| input[i]);
    let split = Split::from_complex(array);
    transform_split::<N, INVERSE, T>(split).into_complex()
}

#[inline(always)]
fn adapt_split<const N: usize, const M: usize, T: Float + Copy>(bins: Split<T, M>) -> Split<T, N> {
    debug_assert_eq!(N, M);
    let mut out = Split {
        re: [T::zero(); N],
        im: [T::zero(); N],
    };
    let mut i = 0;
    while i < N {
        out.re[i] = bins.re[i];
        out.im[i] = bins.im[i];
        i += 1;
    }
    out
}

#[inline]
fn transform_split<const N: usize, const INVERSE: bool, T: Float + FloatConst + 'static>(
    input: Split<T, N>,
) -> Split<T, N> {
    match N {
        1 => adapt_split(input),
        2 => adapt_split(fft2_split(adapt_split(input))),
        3 => adapt_split(prime_split::<3, 1, INVERSE, T>(adapt_split(input))),
        4 => adapt_split(compose_split::<4, 2, 2, INVERSE, T>(
            adapt_split(input),
            transform_split::<2, INVERSE, T>,
            transform_split::<2, INVERSE, T>,
        )),
        5 => adapt_split(prime_split::<5, 2, INVERSE, T>(adapt_split(input))),
        6 => adapt_split(compose_split::<6, 2, 3, INVERSE, T>(
            adapt_split(input),
            transform_split::<2, INVERSE, T>,
            transform_split::<3, INVERSE, T>,
        )),
        7 => adapt_split(prime_split::<7, 3, INVERSE, T>(adapt_split(input))),
        8 => adapt_split(compose_split::<8, 2, 4, INVERSE, T>(
            adapt_split(input),
            transform_split::<2, INVERSE, T>,
            transform_split::<4, INVERSE, T>,
        )),
        9 => adapt_split(compose_split::<9, 3, 3, INVERSE, T>(
            adapt_split(input),
            transform_split::<3, INVERSE, T>,
            transform_split::<3, INVERSE, T>,
        )),
        10 => adapt_split(compose_split::<10, 2, 5, INVERSE, T>(
            adapt_split(input),
            transform_split::<2, INVERSE, T>,
            transform_split::<5, INVERSE, T>,
        )),
        11 => adapt_split(prime_split::<11, 5, INVERSE, T>(adapt_split(input))),
        12 => adapt_split(compose_split::<12, 2, 6, INVERSE, T>(
            adapt_split(input),
            transform_split::<2, INVERSE, T>,
            transform_split::<6, INVERSE, T>,
        )),
        13 => adapt_split(prime_split::<13, 6, INVERSE, T>(adapt_split(input))),
        14 => adapt_split(compose_split::<14, 2, 7, INVERSE, T>(
            adapt_split(input),
            transform_split::<2, INVERSE, T>,
            transform_split::<7, INVERSE, T>,
        )),
        15 => adapt_split(compose_split::<15, 3, 5, INVERSE, T>(
            adapt_split(input),
            transform_split::<3, INVERSE, T>,
            transform_split::<5, INVERSE, T>,
        )),
        16 => adapt_split(compose_split::<16, 2, 8, INVERSE, T>(
            adapt_split(input),
            transform_split::<2, INVERSE, T>,
            transform_split::<8, INVERSE, T>,
        )),
        _ => unreachable!(),
    }
}

#[inline(always)]
fn prime_split<
    const N: usize,
    const HALF: usize,
    const INVERSE: bool,
    T: Float + FloatConst + 'static,
>(
    input: Split<T, N>,
) -> Split<T, N> {
    const { assert!(N >= 3 && N % 2 == 1 && HALF == N / 2) };

    let zero = T::zero();
    let mut sums_re = [zero; HALF];
    let mut sums_im = [zero; HALF];
    let mut diffs_re = [zero; HALF];
    let mut diffs_im = [zero; HALF];

    let mut r_idx = 0;
    while r_idx < HALF {
        let a_idx = r_idx + 1;
        let b_idx = N - 1 - r_idx;

        let ar = input.re[a_idx];
        let ai = input.im[a_idx];
        let br = input.re[b_idx];
        let bi = input.im[b_idx];

        sums_re[r_idx] = ar + br;
        sums_im[r_idx] = ai + bi;
        diffs_re[r_idx] = ar - br;
        diffs_im[r_idx] = ai - bi;

        r_idx += 1;
    }

    let mut dc_re = input.re[0];
    let mut dc_im = input.im[0];
    let mut i = 0;
    while i < HALF {
        dc_re = dc_re + sums_re[i];
        dc_im = dc_im + sums_im[i];
        i += 1;
    }

    let mut pos_re = [zero; HALF];
    let mut pos_im = [zero; HALF];
    let mut neg_re = [zero; HALF];
    let mut neg_im = [zero; HALF];

    let mut k_idx = 0;
    while k_idx < HALF {
        let mut even_re = input.re[0];
        let mut even_im = input.im[0];
        let mut raw_odd_re = zero;
        let mut raw_odd_im = zero;

        let mut r = 0;
        while r < HALF {
            let root = PrimeRoots::<N, HALF>::TABLE[k_idx][r];
            let wr = from_f64_internal::<T>(root.re);
            let wi = from_f64_internal::<T>(root.im);

            even_re = even_re + sums_re[r] * wr;
            even_im = even_im + sums_im[r] * wr;

            raw_odd_re = raw_odd_re + diffs_re[r] * wi;
            raw_odd_im = raw_odd_im + diffs_im[r] * wi;

            r += 1;
        }

        let odd = rotate_odd::<INVERSE, T>(Complex::new(raw_odd_re, raw_odd_im));

        pos_re[k_idx] = even_re + odd.re;
        pos_im[k_idx] = even_im + odd.im;
        neg_re[k_idx] = even_re - odd.re;
        neg_im[k_idx] = even_im - odd.im;

        k_idx += 1;
    }

    let mut out_re = [zero; N];
    let mut out_im = [zero; N];

    out_re[0] = dc_re;
    out_im[0] = dc_im;

    let mut k = 1;
    while k < N {
        if k <= HALF {
            let idx = k - 1;
            out_re[k] = pos_re[idx];
            out_im[k] = pos_im[idx];
        } else {
            let idx = N - 1 - k;
            out_re[k] = neg_re[idx];
            out_im[k] = neg_im[idx];
        }
        k += 1;
    }

    Split {
        re: out_re,
        im: out_im,
    }
}

#[inline(always)]
fn compose_split<
    const N: usize,
    const A: usize,
    const B: usize,
    const INVERSE: bool,
    T: Float + FloatConst + 'static,
>(
    input: Split<T, N>,
    fft_a: impl Fn(Split<T, A>) -> Split<T, A>,
    fft_b: impl Fn(Split<T, B>) -> Split<T, B>,
) -> Split<T, N> {
    const { assert!(A > 0 && B > 0 && N == A * B && N <= MAX_LEN) };

    let zero = T::zero();
    let mut rows_re = [[zero; B]; A];
    let mut rows_im = [[zero; B]; A];

    let mut row = 0;
    while row < A {
        let mut row_in = Split {
            re: [zero; B],
            im: [zero; B],
        };
        let mut idx = 0;
        while idx < B {
            let src_idx = row + A * idx;
            row_in.re[idx] = input.re[src_idx];
            row_in.im[idx] = input.im[src_idx];
            idx += 1;
        }

        let row_out = fft_b(row_in);
        rows_re[row] = row_out.re;
        rows_im[row] = row_out.im;

        row += 1;
    }

    let mut cols_re = [[zero; A]; B];
    let mut cols_im = [[zero; A]; B];

    let mut k = 0;
    while k < B {
        let mut col_in = Split {
            re: [zero; A],
            im: [zero; A],
        };

        col_in.re[0] = rows_re[0][k];
        col_in.im[0] = rows_im[0][k];

        if k == 0 {
            let mut r = 1;
            while r < A {
                col_in.re[r] = rows_re[r][0];
                col_in.im[r] = rows_im[r][0];
                r += 1;
            }
        } else {
            let mut r = 1;
            while r < A {
                let ar = rows_re[r][k];
                let ai = rows_im[r][k];
                let tw = ComposeTwiddles::<N, A, B, INVERSE>::TABLE[r][k];
                let wr = from_f64_internal::<T>(tw.re);
                let wi = from_f64_internal::<T>(tw.im);

                col_in.re[r] = ar * wr - ai * wi;
                col_in.im[r] = ar * wi + ai * wr;

                r += 1;
            }
        }

        let col_out = fft_a(col_in);
        cols_re[k] = col_out.re;
        cols_im[k] = col_out.im;

        k += 1;
    }

    let mut out_re = [zero; N];
    let mut out_im = [zero; N];

    let mut k = 0;
    while k < B {
        let mut r = 0;
        while r < A {
            let out_idx = r * B + k;
            out_re[out_idx] = cols_re[k][r];
            out_im[out_idx] = cols_im[k][r];
            r += 1;
        }
        k += 1;
    }

    Split {
        re: out_re,
        im: out_im,
    }
}

#[inline(always)]
fn fft2_split<T: Float + Copy>(input: Split<T, 2>) -> Split<T, 2> {
    let r0 = input.re[0];
    let r1 = input.re[1];
    let i0 = input.im[0];
    let i1 = input.im[1];
    Split {
        re: [r0 + r1, r0 - r1],
        im: [i0 + i1, i0 - i1],
    }
}

#[inline(always)]
fn adapt<const N: usize, const M: usize, T: Float>(bins: [Complex<T>; M]) -> [Complex<T>; N] {
    debug_assert_eq!(N, M);
    core::array::from_fn(|i| bins[i])
}

trait FastFromF64: Sized {
    fn fast_from_f64(v: f64) -> Self;
}

impl FastFromF64 for f32 {
    #[inline(always)]
    fn fast_from_f64(v: f64) -> Self {
        v as f32
    }
}

impl FastFromF64 for f64 {
    #[inline(always)]
    fn fast_from_f64(v: f64) -> Self {
        v
    }
}

#[inline(always)]
fn from_f64_internal<T: Float + FloatConst + 'static>(v: f64) -> T {
    if TypeId::of::<T>() == TypeId::of::<f32>() {
        let x = f32::fast_from_f64(v);
        // SAFETY: Checked that `T` is `f32`, which matches `x`'s size and alignment.
        unsafe { core::mem::transmute_copy(&x) }
    } else if TypeId::of::<T>() == TypeId::of::<f64>() {
        let x = f64::fast_from_f64(v);
        // SAFETY: Checked that `T` is `f64`, which matches `x`'s size and alignment.
        unsafe { core::mem::transmute_copy(&x) }
    } else {
        T::from(v).unwrap_or_else(|| unreachable!())
    }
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

struct PrimeRoots<const N: usize, const HALF: usize>;

impl<const N: usize, const HALF: usize> PrimeRoots<N, HALF> {
    const TABLE: [[Complex<f64>; HALF]; HALF] = {
        let mut table = [[Complex::new(0.0, 0.0); HALF]; HALF];
        let mut k_idx = 0;
        while k_idx < HALF {
            let mut r_idx = 0;
            while r_idx < HALF {
                let power = ((k_idx + 1) * (r_idx + 1)) % N;
                table[k_idx][r_idx] = twiddle::<N, true>(power);
                r_idx += 1;
            }
            k_idx += 1;
        }
        table
    };
}

struct ComposeTwiddles<const N: usize, const A: usize, const B: usize, const INVERSE: bool>;

impl<const N: usize, const A: usize, const B: usize, const INVERSE: bool>
    ComposeTwiddles<N, A, B, INVERSE>
{
    const TABLE: [[Complex<f64>; B]; A] = {
        const { assert!(A > 0 && B > 0 && N == A * B) };
        let mut table = [[Complex::new(1.0, 0.0); B]; A];
        let mut row = 0;
        while row < A {
            let mut k = 0;
            while k < B {
                if row > 0 && k > 0 {
                    table[row][k] = twiddle::<N, INVERSE>(row * k);
                }
                k += 1;
            }
            row += 1;
        }
        table
    };
}

#[derive(Copy, Clone)]
struct Split<T: Copy, const N: usize> {
    re: [T; N],
    im: [T; N],
}

impl<T: Float + Copy, const N: usize> Split<T, N> {
    #[inline(always)]
    fn from_complex(input: [Complex<T>; N]) -> Self {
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
    fn into_complex(self) -> [Complex<T>; N] {
        let mut out = [Complex::new(T::zero(), T::zero()); N];
        let mut i = 0;
        while i < N {
            out[i] = Complex::new(self.re[i], self.im[i]);
            i += 1;
        }
        out
    }
}

const fn twiddle<const N: usize, const INVERSE: bool>(power: usize) -> Complex<f64> {
    let root = Roots::<N>::VALUES[power % N];
    let im = if INVERSE { root.im } else { -root.im };
    Complex::new(root.re, im)
}

#[inline(always)]
fn fft1<T: Float>(input: [Complex<T>; 1]) -> [Complex<T>; 1] {
    input
}

#[inline(always)]
fn fft2<T: Float>([a, b]: [Complex<T>; 2]) -> [Complex<T>; 2] {
    [a + b, a - b]
}

#[inline(always)]
fn prime<
    const N: usize,
    const HALF: usize,
    const INVERSE: bool,
    T: Float + FloatConst + 'static,
>(
    input: [Complex<T>; N],
) -> [Complex<T>; N] {
    const { assert!(N >= 3 && N % 2 == 1 && HALF == N / 2) };

    let sums: [Complex<T>; HALF] =
        core::array::from_fn(|r_idx| input[r_idx + 1] + input[N - 1 - r_idx]);
    let diffs: [Complex<T>; HALF] =
        core::array::from_fn(|r_idx| input[r_idx + 1] - input[N - 1 - r_idx]);

    let mut dc = input[0];
    let mut i = 0;
    while i < HALF {
        dc = dc + sums[i];
        i += 1;
    }

    let halves: [(Complex<T>, Complex<T>); HALF] = core::array::from_fn(|k_idx| {
        let mut even = input[0];
        let mut raw_odd = Complex::new(T::zero(), T::zero());

        let mut r_idx = 0;
        while r_idx < HALF {
            let root = PrimeRoots::<N, HALF>::TABLE[k_idx][r_idx];
            let re = from_f64_internal::<T>(root.re);
            let im = from_f64_internal::<T>(root.im);
            even = even + sums[r_idx] * re;
            raw_odd = raw_odd + diffs[r_idx] * im;
            r_idx += 1;
        }

        let odd = rotate_odd::<INVERSE, T>(raw_odd);

        (even + odd, even - odd)
    });

    core::array::from_fn(|k| {
        if k == 0 {
            dc
        } else if k <= HALF {
            halves[k - 1].0
        } else {
            halves[N - 1 - k].1
        }
    })
}

// A and B are independent const parameters because stable Rust cannot use
// N / A as an array length or as a const argument to a child transform.
#[inline(always)]
fn compose<
    const N: usize,
    const A: usize,
    const B: usize,
    const INVERSE: bool,
    T: Float + FloatConst + 'static,
>(
    input: [Complex<T>; N],
    fft_a: impl Fn([Complex<T>; A]) -> [Complex<T>; A],
    fft_b: impl Fn([Complex<T>; B]) -> [Complex<T>; B],
) -> [Complex<T>; N] {
    const { assert!(A > 0 && B > 0 && N == A * B && N <= MAX_LEN) };

    let rows: [[Complex<T>; B]; A] =
        core::array::from_fn(|row| fft_b(core::array::from_fn(|i| input[row + A * i])));

    let columns: [[Complex<T>; A]; B] = core::array::from_fn(|k| {
        fft_a(core::array::from_fn(|row| {
            let value = rows[row][k];
            if row == 0 || k == 0 {
                value
            } else {
                let tw = ComposeTwiddles::<N, A, B, INVERSE>::TABLE[row][k];
                let w = Complex::new(from_f64_internal::<T>(tw.re), from_f64_internal::<T>(tw.im));
                value * w
            }
        }))
    });

    core::array::from_fn(|k| columns[k % B][k / B])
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
    if n % 2 == 0 {
        return 2;
    }
    if n % 3 == 0 {
        return 3;
    }
    if n % 5 == 0 {
        return 5;
    }
    let mut d = 7;
    while d * d <= n {
        if n % d == 0 {
            return d;
        }
        d += 2;
    }
    n
}

const fn is_prime(n: usize) -> bool {
    n >= 2 && smallest_factor(n) == n
}