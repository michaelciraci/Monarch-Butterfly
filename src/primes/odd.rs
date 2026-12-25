//! Small odd transforms with up to seven symmetric input pairs.
//! Larger standalone transforms and large prime stages use PrimeButterfly.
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
                            let wr = T::from_f64(root.re);
                            let wi = T::from_f64(root.im);
                            even_re = mul_add(sums_re[$r], wr, even_re);
                            even_im = mul_add(sums_im[$r], wr, even_im);
                            odd_re = mul_add(diffs_re[$r], wi, odd_re);
                            odd_im = mul_add(diffs_im[$r], wi, odd_im);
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
fn rotate_odd<const INVERSE: bool, T: Float>(raw_odd: Complex<T>) -> Complex<T> {
    if INVERSE {
        Complex::new(-raw_odd.im, raw_odd.re)
    } else {
        Complex::new(raw_odd.im, -raw_odd.re)
    }
}
