//! Prime transforms via cyclic convolution.
use super::Split;
use crate::factors::{factorize, smallest_factor};
use crate::planner::{supports_rader, FftPlan, RADER_PLANS};
use crate::{interleaved, Complex, FftRoots, FftScalar, Roots, SimdBackend, MAX_SIMD_LANES};

// Rader reduces a prime-length transform to a cyclic convolution of length N-1.
// The inner transform uses fixed N-element storage because stable Rust cannot
// express N-1 as a generic array length or FFT type.
pub(crate) struct Rader<const N: usize, const INVERSE: bool>;

pub(crate) trait RaderProduct: FftScalar {
    #[inline(always)]
    fn product<const N: usize, const INVERSE: bool>(bins: &mut [Complex<Self>]) {
        Self::convert_product::<N, INVERSE>(bins);
    }

    #[inline(always)]
    fn convert_product<const N: usize, const INVERSE: bool>(bins: &mut [Complex<Self>]) {
        interleaved::multiply_spectrum(
            bins,
            &Rader::<N, INVERSE>::NORMALIZED[..N - 1],
            Self::from_f64,
        );
    }
}

impl RaderProduct for f64 {}
impl RaderProduct for f32 {
    #[inline(always)]
    fn product<const N: usize, const INVERSE: bool>(bins: &mut [Complex<Self>]) {
        if !const { crate::planner::precompute_rader_f32(Self::Simd::LANES) } {
            Self::convert_product::<N, INVERSE>(bins);
            return;
        }
        // Round only after both the DFT and normalization in double precision.
        let kernel = const {
            let mut table = [Complex::new(0.0f32, 0.0); N];
            let mut i = 0;
            while i + 1 < N {
                let z = Rader::<N, INVERSE>::NORMALIZED[i];
                table[i] = Complex::new(z.re as f32, z.im as f32);
                i += 1;
            }
            table
        };
        interleaved::multiply_spectrum(bins, &kernel[..N - 1], core::convert::identity);
    }
}

impl<const N: usize, const INVERSE: bool> Rader<N, INVERSE> {
    const ACTIVE: bool = RADER_PLANS.slot[N] != usize::MAX || (N >= 160 && supports_rader(N));
    const LEN: usize = if N > 1 { N - 1 } else { 1 };

    const NEED_POWERS: bool = {
        #[cfg(feature = "planner-audit-linear-rader")]
        let padded = interleaved::padded::length(N).is_some();
        #[cfg(not(feature = "planner-audit-linear-rader"))]
        let padded = false;
        Self::ACTIVE || padded
    };

    const GENERATOR: usize = {
        let mut generator = 2;
        let mut found = 0;
        while Self::NEED_POWERS && generator < N {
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

    pub(crate) const POWERS: [usize; N] = {
        let mut values = [0; N];
        let mut value = 1;
        let mut i = 0;
        while Self::NEED_POWERS && i < Self::LEN {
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
    const KERNEL_FFT: [Complex<f64>; N] = Self::kernel_fft(Self::LEN, &Self::INNER_ROOTS);

    const fn kernel_fft<const M: usize>(
        length: usize,
        roots: &[Complex<f64>],
    ) -> [Complex<f64>; M] {
        let mut spectrum = [Complex::new(0.0, 0.0); M];
        let mut k = 0;
        while Self::NEED_POWERS && k < length {
            let mut re = 0.0;
            let mut im = 0.0;
            let mut t = 0;
            while t < N - 1 {
                let exponent = Self::POWERS[(Self::LEN - t) % Self::LEN];
                let outer = Roots::<N>::VALUES[exponent];
                let wi = if INVERSE { outer.im } else { -outer.im };
                let inner = roots[(k * t) % length];
                re += outer.re * inner.re + wi * inner.im;
                im += wi * inner.re - outer.re * inner.im;
                t += 1;
            }
            spectrum[k] = Complex::new(re, im);
            k += 1;
        }
        spectrum
    }

    #[cfg(feature = "planner-audit-linear-rader")]
    pub(crate) const fn padded_kernel<const M: usize>() -> [Complex<f64>; M] {
        Self::normalize(Self::kernel_fft::<M>(M, &Roots::<M>::VALUES), M)
    }

    // Fold normalization into the fixed spectrum before rounding.
    pub(crate) const NORMALIZED: [Complex<f64>; N] = Self::normalize(Self::KERNEL_FFT, Self::LEN);

    const fn normalize<const M: usize>(
        mut spectrum: [Complex<f64>; M],
        length: usize,
    ) -> [Complex<f64>; M] {
        let mut i = 0;
        while i < length {
            spectrum[i].re /= length as f64;
            spectrum[i].im /= length as f64;
            i += 1;
        }
        spectrum
    }

    // Zero-pad both operands to obtain a linear convolution, then fold
    // its last N-2 samples back into the first period of length N-1.
    #[cfg(feature = "planner-audit-linear-rader")]
    pub(crate) fn padded<T: FftRoots<M>, const M: usize>(
        input: &[Complex<T>; N],
        output: &mut [Complex<T>; N],
        kernel: &[Complex<T>; M],
    ) {
        const { assert!(Self::GENERATOR != 0 && M >= 2 * Self::LEN - 1 && interleaved::supports(M)) }
        let zero = Complex::new(T::zero(), T::zero());
        let mut values = [zero; M];
        let mut spectrum = [zero; M];
        for (i, x) in values[..Self::LEN].iter_mut().enumerate() {
            *x = input[Self::POWERS[i]];
        }
        interleaved::apply::<T, M, false, false>(&values, &mut spectrum);
        output[0] = input[0] + spectrum[0];
        interleaved::multiply_spectrum(&mut spectrum, kernel, core::convert::identity);
        interleaved::apply::<T, M, true, false>(&spectrum, &mut values);
        for i in 0..Self::LEN {
            let tail = if i + 1 < Self::LEN {
                values[i + Self::LEN]
            } else {
                zero
            };
            output[Self::POWERS[(Self::LEN - i) % Self::LEN]] = input[0] + (values[i] + tail);
        }
    }

    pub(crate) fn convolve<T: FftRoots<M> + RaderProduct, const M: usize>(
        input: &[Complex<T>; N],
        output: &mut [Complex<T>; N],
    ) {
        assert_eq!(M + 1, N);
        let mut values = core::array::from_fn(|i| input[Self::POWERS[i]]);
        let mut spectrum = [Complex::new(T::zero(), T::zero()); M];
        FftPlan::<M, false>::apply_rader_inner::<T>(&values, &mut spectrum);
        // The inner DC bin already sums every sample except input[0].
        output[0] = input[0] + spectrum[0];
        // Fused kernels consume the product internally, so keep their original epilogue.
        let fold_dc = const {
            cfg!(feature = "planner-audit-rader-dc")
                && interleaved::fused::select::<T, M>().is_none()
        };
        if let Some(run) = const { interleaved::fused::select::<T, M>() } {
            if cfg!(feature = "planner-audit-grouped") {
                T::product::<N, INVERSE>(&mut spectrum);
            }
            run(&spectrum, &mut values, &Self::NORMALIZED[..M]);
        } else {
            T::product::<N, INVERSE>(&mut spectrum);
            // The inverse is unnormalized. Its DC coefficient contributes
            // equally to every bin, after the kernel's 1/M scaling.
            if fold_dc {
                spectrum[0] = spectrum[0] + input[0];
            }
            FftPlan::<M, true>::apply_rader_inner::<T>(&spectrum, &mut values);
        }
        let finish = |value: Complex<T>| if fold_dc { value } else { input[0] + value };
        output[1] = finish(values[0]);
        for i in 1..M {
            output[Self::POWERS[M - i]] = finish(values[i]);
        }
    }

    #[inline]
    pub(crate) fn split<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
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
            roots_re[i] = T::from_f64(Self::INNER_ROOTS[i].re);
            roots_im[i] = T::from_f64(Self::INNER_ROOTS[i].im);
            i += 1;
        }
        Self::inner_fft::<T, T::Simd, false>(&values, &mut scratch, &roots_re, &roots_im);
        i = 0;
        while i < N - 1 {
            let kernel = Self::KERNEL_FFT[i];
            let wr = T::from_f64(kernel.re);
            let wi = T::from_f64(kernel.im);
            let ar = scratch.re[i];
            let ai = scratch.im[i];
            scratch.re[i] = ar.mul_add(wr, -ai * wi);
            scratch.im[i] = ai.mul_add(wr, ar * wi);
            i += 1;
        }
        Self::inner_fft::<T, T::Simd, true>(&scratch, &mut values, &roots_re, &roots_im);
        let scale = T::one() / T::from_f64((N - 1) as f64);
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
        let plan = const { factorize(Self::LEN) };
        let factors = plan.factors;
        let mut count = plan.len;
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
