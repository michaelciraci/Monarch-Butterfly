use num_complex::Complex;
use num_traits::{Float, FloatConst};

const MAX_LEN: usize = 30;
const MAX_ODD_HALF: usize = 14;
const MAX_FACTORS: usize = 4;

/// Returns the forward FFT of exactly `N` samples, where `1 <= N <= 30`.
///
/// # Panics
/// Panics if `N` is outside the supported range or the input length is not `N`.
pub fn fft<const N: usize, T: FftRoots<N>, A: AsRef<[Complex<T>]>>(input: A) -> [Complex<T>; N] {
    const {
        assert!(N >= 1 && N <= MAX_LEN, "FFT size must be between 1 and 30");
    }
    transform::<N, false, T>(input.as_ref())
}

/// Returns the unnormalized inverse FFT of exactly `N` samples, where `1 <= N <= 30`.
///
/// # Panics
/// Panics if `N` is outside the supported range or the input length is not `N`.
pub fn ifft<const N: usize, T: FftRoots<N>, A: AsRef<[Complex<T>]>>(input: A) -> [Complex<T>; N] {
    const {
        assert!(N >= 1 && N <= MAX_LEN, "FFT size must be between 1 and 30");
    }
    transform::<N, true, T>(input.as_ref())
}

#[inline(always)]
fn transform<const N: usize, const INVERSE: bool, T: FftRoots<N>>(
    input: &[Complex<T>],
) -> [Complex<T>; N] {
    const {
        assert!(N >= 1 && N <= MAX_LEN, "FFT size must be between 1 and 30");
    }
    assert_eq!(input.len(), N, "input length must match FFT size");
    let array = core::array::from_fn(|i| input[i]);
    FftPlan::<N, INVERSE>::apply_complex(array)
}

mod fft_scalar_sealed {
    use num_traits::{Float, FloatConst};

    pub trait Sealed: Float + FloatConst {
        fn from_f64(v: f64) -> Self;
    }
}

/// Scalar types supported by the fixed-size FFT functions.
#[doc(hidden)]
#[allow(private_bounds)]
pub trait FftScalar: Float + FloatConst + fft_scalar_sealed::Sealed {
    const HALF: Self;
    const SQRT3_OVER_2: Self;
}

impl FftScalar for f32 {
    const HALF: Self = 0.5;
    const SQRT3_OVER_2: Self = 0.866_025_4;
}

impl FftScalar for f64 {
    const HALF: Self = 0.5;
    const SQRT3_OVER_2: Self = 0.866_025_403_784_438_6;
}

impl fft_scalar_sealed::Sealed for f32 {
    #[inline(always)]
    fn from_f64(v: f64) -> Self {
        v as f32
    }
}

impl fft_scalar_sealed::Sealed for f64 {
    #[inline(always)]
    fn from_f64(v: f64) -> Self {
        v
    }
}

/// Compile-time roots stored in the scalar type used by an FFT plan.
#[doc(hidden)]
#[allow(private_bounds)]
pub trait FftRoots<const N: usize>: FftScalar {
    const VALUES: [Complex<Self>; N];
}

macro_rules! impl_fft_roots {
    ($scalar:ty) => {
        impl<const N: usize> FftRoots<N> for $scalar {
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

impl_fft_roots!(f32);
impl_fft_roots!(f64);

#[inline(always)]
fn from_f64_internal<T: FftScalar>(v: f64) -> T {
    <T as fft_scalar_sealed::Sealed>::from_f64(v)
}

#[inline(always)]
fn scalar_twiddle<const N: usize, const INVERSE: bool, T: FftRoots<N>>(power: usize) -> Complex<T> {
    let root = <T as FftRoots<N>>::VALUES[power % N];
    Complex::new(root.re, if INVERSE { root.im } else { -root.im })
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

// Odd-length butterfly plan. Coefficients and input-pair indices are computed
// at compile time. `HALF` is explicit because stable Rust does not yet allow
// `N / 2` as an array length.
#[cfg(test)]
struct PrimeButterflyReference<const N: usize, const HALF: usize, const INVERSE: bool>;

#[cfg(test)]
impl<const N: usize, const HALF: usize, const INVERSE: bool>
    PrimeButterflyReference<N, HALF, INVERSE>
{
    const COS: [[f64; MAX_ODD_HALF]; MAX_ODD_HALF] = {
        let mut out = [[0.0; MAX_ODD_HALF]; MAX_ODD_HALF];
        let mut k = 0;
        while k < HALF {
            let mut r = 0;
            while r < HALF {
                out[k][r] = twiddle::<N, true>(((k + 1) * (r + 1)) % N).re;
                r += 1;
            }
            k += 1;
        }
        out
    };

    const SIN: [[f64; MAX_ODD_HALF]; MAX_ODD_HALF] = {
        let mut out = [[0.0; MAX_ODD_HALF]; MAX_ODD_HALF];
        let mut k = 0;
        while k < HALF {
            let mut r = 0;
            while r < HALF {
                out[k][r] = twiddle::<N, true>(((k + 1) * (r + 1)) % N).im;
                r += 1;
            }
            k += 1;
        }
        out
    };
}

// Cooley-Tukey plan: factorization parameters and twiddles are compile-time
// data; the associated kernels operate directly from that plan.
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

#[cfg(test)]
const fn twiddle<const N: usize, const INVERSE: bool>(power: usize) -> Complex<f64> {
    let root = Roots::<N>::VALUES[power % N];
    let im = if INVERSE { root.im } else { -root.im };
    Complex::new(root.re, im)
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

const fn has_radix3_power_of_two(n: usize) -> bool {
    if n < 6 || n % 3 != 0 {
        return false;
    }
    let m = n / 3;
    m & (m - 1) == 0
}

const fn prefer_direct_odd<const N: usize>() -> bool {
    let plan = factorize(N);
    let mut radix_sum = 0;
    let mut i = 0;
    while i < plan.len {
        radix_sum += plan.factors[i];
        i += 1;
    }

    // Account for the fixed recursive and scratch-buffer overhead in the
    // mixed-radix path when comparing it with the direct symmetric kernel.
    N * N <= N * radix_sum + 32 * plan.len
}

#[derive(Copy, Clone)]
enum Algorithm {
    Identity,
    Radix2,
    Radix3Square,
    Radix3PowerOfTwo,
    OddButterfly,
    Composite,
}

// The size is decomposed once as const data. The selected branch and each
// factor slot are then specialized independently for every `N`.
struct FftPlan<const N: usize, const INVERSE: bool>;

impl<const N: usize, const INVERSE: bool> FftPlan<N, INVERSE> {
    const ALGORITHM: Algorithm = if N == 1 {
        Algorithm::Identity
    } else if N.is_power_of_two() {
        Algorithm::Radix2
    } else if has_radix3_square(N) && !prefer_direct_odd::<N>() {
        Algorithm::Radix3Square
    } else if has_radix3_power_of_two(N) {
        Algorithm::Radix3PowerOfTwo
    } else if N % 2 == 1 && (is_prime(N) || prefer_direct_odd::<N>()) {
        Algorithm::OddButterfly
    } else {
        Algorithm::Composite
    };

    #[inline(always)]
    fn apply<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        match Self::ALGORITHM {
            Algorithm::Identity => input,
            Algorithm::Radix2 => Radix2Butterfly::<N, INVERSE>::split(input),
            Algorithm::Radix3Square => Radix3Square::<N, INVERSE>::split(input),
            Algorithm::Radix3PowerOfTwo => Radix3PowerOfTwo::<N, INVERSE>::split(input),
            Algorithm::OddButterfly => OddButterfly::<N>::split::<INVERSE, T>(input),
            Algorithm::Composite => CooleyTukey::<N, INVERSE>::split(input),
        }
    }

    #[inline(always)]
    fn apply_complex<T: FftRoots<N>>(input: [Complex<T>; N]) -> [Complex<T>; N] {
        match Self::ALGORITHM {
            Algorithm::OddButterfly if N / 2 > 2 => {
                OddButterfly::<N>::split_complex::<INVERSE, T>(input)
            }
            _ => Self::apply(Split::from_complex(input)).into_complex(),
        }
    }
}

struct Radix2Butterfly<const N: usize, const INVERSE: bool>;

macro_rules! radix2_stage {
    ($output:ident, $len:expr) => {
        if N >= $len {
            let half = $len / 2;
            let mut base = 0;
            while base < N {
                let mut j = 0;
                while j < half {
                    let a = base + j;
                    let b = a + half;
                    let tw = scalar_twiddle::<N, INVERSE, T>(j * (N / $len));
                    let wr = tw.re;
                    let wi = tw.im;
                    let tr = $output.re[b].mul_add(wr, -$output.im[b] * wi);
                    let ti = $output.im[b].mul_add(wr, $output.re[b] * wi);
                    let ar = $output.re[a];
                    let ai = $output.im[a];
                    $output.re[a] = ar + tr;
                    $output.im[a] = ai + ti;
                    $output.re[b] = ar - tr;
                    $output.im[b] = ai - ti;
                    j += 1;
                }
                base += $len;
            }
        }
    };
}

macro_rules! radix4_butterfly {
    ($output:ident, $base:ident, $len:literal, $j:literal) => {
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
    ($output:ident, $len:literal) => {
        if N >= $len {
            let mut base = 0;
            while base < N {
                radix4_butterfly!($output, base, $len, 0);
                radix4_butterfly!($output, base, $len, 1);
                radix4_butterfly!($output, base, $len, 2);
                radix4_butterfly!($output, base, $len, 3);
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

    const BIT_REVERSED: [usize; N] = {
        let mut indices = [0; N];
        let mut i = 0;
        while i < N {
            let mut source = i;
            let mut reversed = 0;
            let mut bit = 0;
            while bit < Self::BITS {
                reversed = (reversed << 1) | (source & 1);
                source >>= 1;
                bit += 1;
            }
            indices[i] = reversed;
            i += 1;
        }
        indices
    };

    const DIGIT_REVERSED: [usize; N] = {
        let bits = Self::BITS;
        let mut widths = [0; MAX_FACTORS];
        let mut groups = 0;
        while groups < bits / 2 {
            widths[groups] = 2;
            groups += 1;
        }
        if bits % 2 == 1 {
            widths[groups] = 1;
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

    #[inline(always)]
    fn split<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        let zero = T::zero();
        let mut output = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut i = 0;
        while i < N {
            let source = if Self::BITS <= 3 {
                Self::DIGIT_REVERSED[i]
            } else {
                Self::BIT_REVERSED[i]
            };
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
            radix2_stage!(output, 2);
            radix2_stage!(output, 4);
            radix2_stage!(output, 8);
            radix2_stage!(output, 16);
        }
        output
    }
}

// Odd-length butterflies use fixed-capacity tables so `N / 2` never needs to be
// expressed as an array length or another const generic parameter.
struct OddButterfly<const N: usize>;

impl<const N: usize> OddButterfly<N> {
    const INPUT_PAIRS: [(usize, usize); MAX_ODD_HALF] = {
        let mut pairs = [(0, 0); MAX_ODD_HALF];
        let mut i = 0;
        while i < N / 2 && i < MAX_ODD_HALF {
            pairs[i] = (i + 1, N - 1 - i);
            i += 1;
        }
        pairs
    };

    const COS: [[f64; MAX_ODD_HALF]; MAX_ODD_HALF] = {
        let mut out = [[0.0; MAX_ODD_HALF]; MAX_ODD_HALF];
        let half = if N / 2 < MAX_ODD_HALF {
            N / 2
        } else {
            MAX_ODD_HALF
        };
        let mut k = 0;
        while k < half {
            let mut r = 0;
            while r < half {
                out[k][r] = Roots::<N>::VALUES[((k + 1) * (r + 1)) % N].re;
                r += 1;
            }
            k += 1;
        }
        out
    };

    const SIN: [[f64; MAX_ODD_HALF]; MAX_ODD_HALF] = {
        let mut out = [[0.0; MAX_ODD_HALF]; MAX_ODD_HALF];
        let half = if N / 2 < MAX_ODD_HALF {
            N / 2
        } else {
            MAX_ODD_HALF
        };
        let mut k = 0;
        while k < half {
            let mut r = 0;
            while r < half {
                out[k][r] = Roots::<N>::VALUES[((k + 1) * (r + 1)) % N].im;
                r += 1;
            }
            k += 1;
        }
        out
    };

    #[inline(always)]
    fn split_complex<const INVERSE: bool, T: FftScalar>(input: [Complex<T>; N]) -> [Complex<T>; N] {
        let zero = T::zero();
        let half = N / 2;
        let mut dc = input[0];
        let mut r = 0;
        while r < half {
            let (a, b) = Self::INPUT_PAIRS[r];
            dc.re = dc.re + (input[a].re + input[b].re);
            dc.im = dc.im + (input[a].im + input[b].im);
            r += 1;
        }

        let mut output = [Complex::new(zero, zero); N];
        output[0] = dc;
        let mut k = 0;
        while k < half {
            let mut even_re = input[0].re;
            let mut even_im = input[0].im;
            let mut odd_re = zero;
            let mut odd_im = zero;
            let mut r = 0;
            while r < half {
                let (a, b) = Self::INPUT_PAIRS[r];
                let sum_re = input[a].re + input[b].re;
                let sum_im = input[a].im + input[b].im;
                let diff_re = input[a].re - input[b].re;
                let diff_im = input[a].im - input[b].im;
                let wr = from_f64_internal::<T>(Self::COS[k][r]);
                let wi = from_f64_internal::<T>(Self::SIN[k][r]);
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
        output
    }

    #[inline(always)]
    fn split<const INVERSE: bool, T: FftScalar>(input: Split<T, N>) -> Split<T, N> {
        if N / 2 <= 2 {
            Self::split_direct::<INVERSE, T>(input)
        } else {
            Self::split_unrolled::<INVERSE, T>(input)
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
        while k < half {
            let mut even_re = input.re[0];
            let mut even_im = input.im[0];
            let mut odd_re = zero;
            let mut odd_im = zero;
            let mut r = 0;
            while r < half {
                let wr = from_f64_internal::<T>(Self::COS[k][r]);
                let wi = from_f64_internal::<T>(Self::SIN[k][r]);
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
                    let (a_idx, b_idx) = Self::INPUT_PAIRS[$r];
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
                            let wr = from_f64_internal::<T>(Self::COS[$k][$r]);
                            let wi = from_f64_internal::<T>(Self::SIN[$k][$r]);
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

// Mixed-radix Cooley-Tukey. Recursion consumes the const factor plan while
// both work arrays keep a fixed capacity of `N`.
struct CooleyTukey<const N: usize, const INVERSE: bool>;

macro_rules! cooley_stage {
    ($method:ident, $next:ident, $depth:literal, $prefix:expr) => {
        #[cfg_attr(debug_assertions, inline)]
        #[cfg_attr(not(debug_assertions), inline(always))]
        #[allow(clippy::too_many_arguments)]
        fn $method<T: FftRoots<N>>(
            input: &Split<T, N>,
            input_start: usize,
            input_stride: usize,
            output_start: usize,
            output: &mut Split<T, N>,
            scratch: &mut Split<T, N>,
        ) {
            let plan = Self::FACTORIZATION;
            if plan.len <= $depth {
                output.re[output_start] = input.re[input_start];
                output.im[output_start] = input.im[input_start];
                return;
            }

            let len = N / $prefix;
            let radix = plan.factors[$depth];
            let sub_len = len / radix;
            let root_scale = N / len;

            macro_rules! branch {
                ($branch:literal, $radix:ident, $input:ident, $input_start:ident,
                         $input_stride:ident, $sub_len:ident, $scratch:ident, $output:ident) => {
                    if $branch < $radix {
                        Self::$next(
                            $input,
                            $input_start + $branch * $input_stride,
                            $input_stride * $radix,
                            output_start + $branch * $sub_len,
                            $scratch,
                            $output,
                        );
                    }
                };
            }
            branch!(
                0,
                radix,
                input,
                input_start,
                input_stride,
                sub_len,
                scratch,
                output
            );
            branch!(
                1,
                radix,
                input,
                input_start,
                input_stride,
                sub_len,
                scratch,
                output
            );
            branch!(
                2,
                radix,
                input,
                input_start,
                input_stride,
                sub_len,
                scratch,
                output
            );
            branch!(
                3,
                radix,
                input,
                input_start,
                input_stride,
                sub_len,
                scratch,
                output
            );
            branch!(
                4,
                radix,
                input,
                input_start,
                input_stride,
                sub_len,
                scratch,
                output
            );
            branch!(
                5,
                radix,
                input,
                input_start,
                input_stride,
                sub_len,
                scratch,
                output
            );
            branch!(
                6,
                radix,
                input,
                input_start,
                input_stride,
                sub_len,
                scratch,
                output
            );

            let mut branch_index = 7;
            while branch_index < radix {
                Self::$next(
                    input,
                    input_start + branch_index * input_stride,
                    input_stride * radix,
                    output_start + branch_index * sub_len,
                    scratch,
                    output,
                );
                branch_index += 1;
            }

            Self::combine_q::<0, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<1, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<2, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<3, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<4, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<5, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<6, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<7, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<8, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<9, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<10, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<11, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<12, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<13, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<14, T>(scratch, output, output_start, sub_len, radix, root_scale);
            Self::combine_q::<15, T>(scratch, output, output_start, sub_len, radix, root_scale);
        }
    };
}

impl<const N: usize, const INVERSE: bool> CooleyTukey<N, INVERSE> {
    const FACTORIZATION: Factorization = factorize(N);

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn combine_q<const Q: usize, T: FftRoots<N>>(
        scratch: &Split<T, N>,
        output: &mut Split<T, N>,
        output_start: usize,
        sub_len: usize,
        radix: usize,
        root_scale: usize,
    ) {
        if Q < sub_len {
            Self::combine(scratch, output, output_start, Q, sub_len, radix, root_scale);
        }
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn combine_radix<const R: usize, T: FftRoots<N>>(
        scratch: &Split<T, N>,
        output: &mut Split<T, N>,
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
        let mut j = 0;
        while j < R {
            let index = output_start + j * sub_len + q;
            let tw = scalar_twiddle::<N, INVERSE, T>(j * q * root_scale);
            let wr = tw.re;
            let wi = tw.im;
            values.re[j] = scratch.re[index] * wr - scratch.im[index] * wi;
            values.im[j] = scratch.re[index] * wi + scratch.im[index] * wr;
            j += 1;
        }

        let transformed = OddButterfly::<R>::split::<INVERSE, T>(values);

        let mut r = 0;
        while r < R {
            let index = output_start + q + r * sub_len;
            output.re[index] = transformed.re[r];
            output.im[index] = transformed.im[r];
            r += 1;
        }
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn combine_radix2<T: FftRoots<N>>(
        scratch: &Split<T, N>,
        output: &mut Split<T, N>,
        output_start: usize,
        q: usize,
        sub_len: usize,
        root_scale: usize,
    ) {
        let a = output_start + q;
        let b = a + sub_len;
        let tw = scalar_twiddle::<N, INVERSE, T>(q * root_scale);
        let wr = tw.re;
        let wi = tw.im;
        let br = scratch.re[b] * wr - scratch.im[b] * wi;
        let bi = scratch.re[b] * wi + scratch.im[b] * wr;
        output.re[a] = scratch.re[a] + br;
        output.im[a] = scratch.im[a] + bi;
        output.re[b] = scratch.re[a] - br;
        output.im[b] = scratch.im[a] - bi;
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn combine_radix3<T: FftRoots<N>>(
        scratch: &Split<T, N>,
        output: &mut Split<T, N>,
        output_start: usize,
        q: usize,
        sub_len: usize,
        root_scale: usize,
    ) {
        let i0 = output_start + q;
        let i1 = i0 + sub_len;
        let i2 = i1 + sub_len;

        let tw1 = scalar_twiddle::<N, INVERSE, T>(q * root_scale);
        let wr1 = tw1.re;
        let wi1 = tw1.im;
        let x1r = scratch.re[i1] * wr1 - scratch.im[i1] * wi1;
        let x1i = scratch.re[i1] * wi1 + scratch.im[i1] * wr1;

        let tw2 = scalar_twiddle::<N, INVERSE, T>(2 * q * root_scale);
        let wr2 = tw2.re;
        let wi2 = tw2.im;
        let x2r = scratch.re[i2] * wr2 - scratch.im[i2] * wi2;
        let x2i = scratch.re[i2] * wi2 + scratch.im[i2] * wr2;

        let sum_re = x1r + x2r;
        let sum_im = x1i + x2i;
        let half = T::HALF;
        let scale = T::SQRT3_OVER_2;
        let direction = if INVERSE { -T::one() } else { T::one() };
        let even_re = scratch.re[i0] - sum_re * half;
        let even_im = scratch.im[i0] - sum_im * half;
        let difference_re = x1r - x2r;
        let difference_im = x1i - x2i;
        let odd_re = difference_im * scale * direction;
        let odd_im = -difference_re * scale * direction;

        output.re[i0] = scratch.re[i0] + sum_re;
        output.im[i0] = scratch.im[i0] + sum_im;
        output.re[i1] = even_re + odd_re;
        output.im[i1] = even_im + odd_im;
        output.re[i2] = even_re - odd_re;
        output.im[i2] = even_im - odd_im;
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn combine<T: FftRoots<N>>(
        scratch: &Split<T, N>,
        output: &mut Split<T, N>,
        output_start: usize,
        q: usize,
        sub_len: usize,
        radix: usize,
        root_scale: usize,
    ) {
        match radix {
            2 => Self::combine_radix2(scratch, output, output_start, q, sub_len, root_scale),
            3 => Self::combine_radix3(scratch, output, output_start, q, sub_len, root_scale),
            5 => Self::combine_radix::<5, T>(scratch, output, output_start, q, sub_len, root_scale),
            7 => Self::combine_radix::<7, T>(scratch, output, output_start, q, sub_len, root_scale),
            11 => {
                Self::combine_radix::<11, T>(scratch, output, output_start, q, sub_len, root_scale)
            }
            13 => {
                Self::combine_radix::<13, T>(scratch, output, output_start, q, sub_len, root_scale)
            }
            _ => unreachable!("unsupported factor in fixed-size FFT plan"),
        }
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn split<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        let zero = T::zero();
        let mut output = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut scratch = output;
        Self::stage0(&input, 0, 1, 0, &mut output, &mut scratch);
        output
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

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn stage4<T: FftRoots<N>>(
        input: &Split<T, N>,
        input_start: usize,
        _input_stride: usize,
        output_start: usize,
        output: &mut Split<T, N>,
        _scratch: &mut Split<T, N>,
    ) {
        output.re[output_start] = input.re[input_start];
        output.im[output_start] = input.im[input_start];
    }
}

#[cfg(test)]
impl<const N: usize, const HALF: usize, const INVERSE: bool>
    PrimeButterflyReference<N, HALF, INVERSE>
{
    #[inline(always)]
    fn complex<T: FftScalar>(input: [Complex<T>; N]) -> [Complex<T>; N] {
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
                let re = from_f64_internal::<T>(Self::COS[k_idx][r_idx]);
                let im = from_f64_internal::<T>(Self::SIN[k_idx][r_idx]);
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

#[cfg(test)]
mod prime_split_tests {
    use super::*;

    fn check_against_generic<const N: usize, const HALF: usize, T>(epsilon: T)
    where
        T: FftRoots<N> + core::fmt::Debug,
    {
        let input = Split {
            re: core::array::from_fn(|i| T::from(i as f64 * 0.17 - 0.4).unwrap()),
            im: core::array::from_fn(|i| T::from(0.3 - i as f64 * 0.09).unwrap()),
        };

        let forward = FftPlan::<N, false>::apply(input);
        let forward_reference = Split::from_complex(
            PrimeButterflyReference::<N, HALF, false>::complex::<T>(input.into_complex()),
        );
        let inverse = FftPlan::<N, true>::apply(input);
        let inverse_reference = Split::from_complex(
            PrimeButterflyReference::<N, HALF, true>::complex::<T>(input.into_complex()),
        );

        for i in 0..N {
            assert!(
                (forward.re[i] - forward_reference.re[i]).abs() < epsilon,
                "forward re[{i}]: {:?} vs {:?}",
                forward.re[i],
                forward_reference.re[i]
            );
            assert!(
                (forward.im[i] - forward_reference.im[i]).abs() < epsilon,
                "forward im[{i}]: {:?} vs {:?}",
                forward.im[i],
                forward_reference.im[i]
            );
            assert!(
                (inverse.re[i] - inverse_reference.re[i]).abs() < epsilon,
                "inverse re[{i}]: {:?} vs {:?}",
                inverse.re[i],
                inverse_reference.re[i]
            );
            assert!(
                (inverse.im[i] - inverse_reference.im[i]).abs() < epsilon,
                "inverse im[{i}]: {:?} vs {:?}",
                inverse.im[i],
                inverse_reference.im[i]
            );
        }
    }

    #[test]
    fn odd_prime_f32_kernels_match_direct_reference() {
        check_against_generic::<3, 1, f32>(1.0e-5);
        check_against_generic::<5, 2, f32>(1.0e-5);
        check_against_generic::<7, 3, f32>(1.0e-5);
        check_against_generic::<11, 5, f32>(1.0e-5);
        check_against_generic::<13, 6, f32>(1.0e-5);
    }

    #[test]
    fn odd_prime_f64_kernels_match_direct_reference() {
        check_against_generic::<3, 1, f64>(1.0e-12);
        check_against_generic::<5, 2, f64>(1.0e-12);
        check_against_generic::<7, 3, f64>(1.0e-12);
        check_against_generic::<11, 5, f64>(1.0e-12);
        check_against_generic::<13, 6, f64>(1.0e-12);
    }
}
