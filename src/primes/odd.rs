//! Small odd transforms with up to seven symmetric input pairs.
//! Larger standalone transforms and large prime stages use PrimeButterfly.
use crate::butterflies::unrolled;
use crate::fallback::Split;
use crate::roots::Roots;
use crate::simd::mul_add;
use crate::{Complex, FftScalar};
use num_traits::Float;

const MAX_PAIRS: usize = 7;

// Odd-length butterflies use fixed-capacity pair storage so `N / 2` never needs
// to be expressed as an array length or another const generic parameter.
pub(crate) struct OddButterfly<const N: usize, const SWAP: bool = false>;

impl<const N: usize, const SWAP: bool> OddButterfly<N, SWAP> {
    pub(crate) const SUPPORTED: bool = N % 2 == 1 && N / 2 <= MAX_PAIRS;

    // Reversing all non-DC inputs exchanges the two members of each pair.
    #[inline(always)]
    fn pair(r: usize) -> (usize, usize) {
        let (a, b) = (r + 1, N - 1 - r);
        if SWAP {
            (b, a)
        } else {
            (a, b)
        }
    }

    #[inline(always)]
    pub(crate) fn apply<const INVERSE: bool, T: FftScalar>(
        input: &[Complex<T>; N],
        output: &mut [Complex<T>; N],
    ) {
        assert!(Self::SUPPORTED);
        let zero = T::zero();
        let half = N / 2;
        if half <= 2 {
            return Self::split::<INVERSE, T>(Split::from_complex(input)).write_complex(output);
        }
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
                let wr = T::from_f64(root.re);
                let wi = T::from_f64(root.im);
                even_re = mul_add(sum_re, wr, even_re);
                even_im = mul_add(sum_im, wr, even_im);
                odd_re = mul_add(diff_re, wi, odd_re);
                odd_im = mul_add(diff_im, wi, odd_im);
                r += 1;
            }
            let odd = rotate_odd::<INVERSE, T>(Complex::new(odd_re, odd_im));
            output[k + 1] = Complex::new(even_re + odd.re, even_im + odd.im);
            output[N - 1 - k] = Complex::new(even_re - odd.re, even_im - odd.im);
            k += 1;
        }
    }

    #[inline(always)]
    pub(super) fn split<const INVERSE: bool, T: FftScalar>(input: Split<T, N>) -> Split<T, N> {
        assert!(Self::SUPPORTED);
        let zero = T::zero();
        let half = N / 2;
        let mut sums_re = [zero; MAX_PAIRS];
        let mut sums_im = [zero; MAX_PAIRS];
        let mut diffs_re = [zero; MAX_PAIRS];
        let mut diffs_im = [zero; MAX_PAIRS];
        let mut dc_re = input.re[0];
        let mut dc_im = input.im[0];

        unrolled::<_, MAX_PAIRS>(
            #[inline(always)]
            |r| {
                if r < half {
                    let (a, b) = Self::pair(r);
                    sums_re[r] = input.re[a] + input.re[b];
                    sums_im[r] = input.im[a] + input.im[b];
                    diffs_re[r] = input.re[a] - input.re[b];
                    diffs_im[r] = input.im[a] - input.im[b];
                    dc_re = dc_re + sums_re[r];
                    dc_im = dc_im + sums_im[r];
                }
            },
        );

        let mut out = Split {
            re: [zero; N],
            im: [zero; N],
        };
        out.re[0] = dc_re;
        out.im[0] = dc_im;

        unrolled::<_, MAX_PAIRS>(
            #[inline(always)]
            |k| {
                if k >= half {
                    return;
                }
                let mut even = Complex::new(input.re[0], input.im[0]);
                let mut odd = Complex::new(zero, zero);
                // Unused pairs are zero.
                unrolled::<_, MAX_PAIRS>(
                    #[inline(always)]
                    |r| {
                        let root = Roots::<N>::VALUES[(k + 1) * (r + 1) % N];
                        let wr = T::from_f64(root.re);
                        let wi = T::from_f64(root.im);
                        even.re = mul_add(sums_re[r], wr, even.re);
                        even.im = mul_add(sums_im[r], wr, even.im);
                        odd.re = mul_add(diffs_re[r], wi, odd.re);
                        odd.im = mul_add(diffs_im[r], wi, odd.im);
                    },
                );
                let odd = rotate_odd::<INVERSE, T>(odd);
                out.re[k + 1] = even.re + odd.re;
                out.im[k + 1] = even.im + odd.im;
                out.re[N - 1 - k] = even.re - odd.re;
                out.im[N - 1 - k] = even.im - odd.im;
            },
        );
        out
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
