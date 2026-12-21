//! Mixed-radix stages over one fixed-size scratch buffer.
use super::{CooleyBuffer, OddButterfly, PrimeButterfly, Split};
use crate::factors::{factorize, Factorization};
use crate::{scalar_twiddle, FftRoots, Roots, SimdBackend, MAX_SIMD_LANES};

// Mixed-radix Cooley-Tukey. Recursion consumes the const factor plan and
// combines each completed stage in place in one fixed-capacity output buffer.
pub(crate) struct CooleyTukey<const N: usize, const INVERSE: bool>;

macro_rules! cooley_stage {
    ($method:ident, $next:ident, $depth:literal) => {
        #[inline]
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

            // The stride is the product of the preceding radices.
            let len = N / input_stride;
            let radix = plan.factors[$depth];
            let sub_len = len / radix;
            let root_scale = input_stride;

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
    pub(super) const FACTORIZATION: Factorization = factorize(N);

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
                let wr = B::splat(T::from_f64(root.re));
                let wi = B::splat(T::from_f64(root.im));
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
    fn combine_small<const R: usize, T: FftRoots<N>, B: SimdBackend<T>>(
        buffer: &mut CooleyBuffer<T, N>,
        output_start: usize,
        sub_len: usize,
        root_scale: usize,
    ) {
        if sub_len == 1 {
            return Self::combine_leaf_in_place::<R, T>(buffer, output_start);
        }
        let mut q = 0;
        while q + B::LANES <= sub_len {
            Self::combine_radix_vector_in_place::<R, T, B>(
                buffer,
                output_start,
                q,
                sub_len,
                root_scale,
            );
            q += B::LANES;
        }
        while q < sub_len {
            Self::combine_radix_in_place::<R, T>(buffer, output_start, q, sub_len, root_scale);
            q += 1;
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
        match radix {
            5 => Self::combine_small::<5, T, B>(buffer, output_start, sub_len, root_scale),
            7 => Self::combine_small::<7, T, B>(buffer, output_start, sub_len, root_scale),
            11 => Self::combine_small::<11, T, B>(buffer, output_start, sub_len, root_scale),
            13 => Self::combine_small::<13, T, B>(buffer, output_start, sub_len, root_scale),
            _ => {
                // Factors are ascending. Two factors >= 17 would exceed MAX_LEN,
                // so a larger prime is always the final stage.
                assert!(radix > 13 && sub_len == 1);
                PrimeButterfly::<T, N, INVERSE, DEPTH>::combine_in_place::<B>(
                    buffer,
                    output_start,
                    radix,
                );
            }
        }
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    pub(crate) fn split<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        let mut output = CooleyBuffer::uninit();
        Self::stage0(&input, 0, 1, 0, &mut output);
        output.into_split()
    }

    cooley_stage!(stage0, stage1, 0);
    cooley_stage!(stage1, stage2, 1);
    cooley_stage!(stage2, stage3, 2);
    cooley_stage!(stage3, stage4, 3);
    cooley_stage!(stage4, stage5, 4);
    cooley_stage!(stage5, stage6, 5);
    cooley_stage!(stage6, stage7, 6);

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

#[test]
fn default_factor_order_is_unchanged() {
    let plan = CooleyTukey::<192, false>::FACTORIZATION;
    assert_eq!(&plan.factors[..plan.len], &[2, 2, 2, 2, 2, 2, 3]);
}

#[test]
fn supported_lengths_fit_the_stage_dispatch() {
    for n in 1..=crate::MAX_LEN {
        let plan = factorize(n);
        let factors = &plan.factors[..plan.len];
        // Powers of two bypass the seven-stage mixed kernel.
        assert!(factors.len() <= 7 || n.is_power_of_two(), "length {n}");
        assert!(factors.is_sorted());
        assert_eq!(factors.iter().product::<usize>(), n);
        for (depth, &radix) in factors.iter().enumerate() {
            assert!(crate::factors::is_prime(radix));
            if radix > 13 {
                assert_eq!(depth + 1, plan.len, "length {n}");
            }
        }
    }
}

// Exercise the split path even on hosts where public dispatch prefers tiles.
#[test]
fn split_stages_match_direct_dft() {
    fn check<const N: usize, const INVERSE: bool>()
    where
        f64: FftRoots<N>,
    {
        let input = core::array::from_fn(|i| crate::Complex::new((i % 7) as f64, (i % 11) as f64));
        let actual = CooleyTukey::<N, INVERSE>::split(Split::from_complex(&input));
        for k in 0..N {
            let expected: crate::Complex<f64> = input
                .iter()
                .enumerate()
                .map(|(i, x)| *x * scalar_twiddle::<N, INVERSE, f64>(i * k))
                .sum();
            assert!(
                (actual.re[k] - expected.re).abs() < 1e-9,
                "N={N}, real bin {k}"
            );
            assert!(
                (actual.im[k] - expected.im).abs() < 1e-9,
                "N={N}, imaginary bin {k}"
            );
        }
    }
    check::<25, false>();
    check::<49, true>();
    check::<121, false>();
    check::<169, true>();
    check::<194, false>();
    check::<192, true>();
}
