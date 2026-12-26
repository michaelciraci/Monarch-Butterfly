//! Prime transforms via cyclic convolution.
use crate::factors::{Below, generator, is_prime};
use crate::planner::{Kernel, PADDED_RADER};
use crate::roots::Roots;
use crate::simd::{gather, mul_add};
use crate::with_const::with_const;
use crate::{Complex, FftScalar, SimdBackend};
use core::mem::MaybeUninit;

// Rader reduces a prime-length transform to a cyclic convolution of length N-1.
// The table of powers has N elements because stable Rust cannot express N-1 as a
// generic array length.
pub(crate) struct Rader<const N: usize, const INVERSE: bool>;

/// Starts on a cache line, so that vectors never straddle two.
#[repr(align(64))]
struct Buffer<S, const M: usize>([S; M]);

impl<const N: usize, const INVERSE: bool> Rader<N, INVERSE> {
    const ACTIVE: bool = N > 2 && is_prime(N);
    const LEN: usize = if N > 1 { N - 1 } else { 1 };

    const GENERATOR: usize = if Self::ACTIVE { generator(N) } else { 0 };

    pub(crate) const POWERS: [Below<N>; N] = {
        let mut values = [Below::new(0); N];
        let mut value = 1;
        let mut i = 0;
        while Self::ACTIVE && i < Self::LEN {
            values[i] = Below::new(value);
            value = value * Self::GENERATOR % N;
            i += 1;
        }
        values
    };

    /// Normalized transform of the convolution kernel at M points, computed once
    /// because it does not depend on the input. If M is above N - 1, a second
    /// copy of the kernel wraps around the end, so that the first N - 1 results
    /// of the longer convolution are those of the original one.
    pub(crate) const fn spectrum<const M: usize>() -> [Complex<f64>; M] {
        let mut spectrum = [Complex::new(0.0, 0.0); M];
        let mut k = 0;
        while k < M {
            let mut re = 0.0;
            let mut im = 0.0;
            let mut t = 0;
            while t < N - 1 {
                let exponent = Self::POWERS[(Self::LEN - t) % Self::LEN].get();
                let outer = Roots::<N>::VALUES[exponent];
                let wi = if INVERSE { outer.im } else { -outer.im };
                let inner = Roots::<M>::VALUES[(k * t) % M];
                re += outer.re * inner.re + wi * inner.im;
                im += wi * inner.re - outer.re * inner.im;
                if M > Self::LEN && t > 0 {
                    let inner = Roots::<M>::VALUES[(k * (M - Self::LEN + t)) % M];
                    re += outer.re * inner.re + wi * inner.im;
                    im += wi * inner.re - outer.re * inner.im;
                }
                t += 1;
            }
            // Normalize here, before anything is rounded.
            spectrum[k] = Complex::new(re / M as f64, im / M as f64);
            k += 1;
        }
        spectrum
    }

    /// The convolution at length N - 1.
    #[inline(always)]
    pub(crate) fn run<T: FftScalar>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
        let run: Kernel<T, N> = const { with_const!(N, P => Self::convolve::<T, { P - 1 }>) };
        run(input, output);
    }

    /// The same at a longer length with a fast transform.
    pub(crate) fn run_padded<T: FftScalar>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
        Self::convolve::<T, PADDED_RADER>(input, output);
    }

    // A second forward transform replaces the inverse. It returns the same
    // results in reverse order, which is ascending powers of the generator.
    fn convolve<T: FftScalar, const M: usize>(
        input: &[Complex<T>; N],
        output: &mut [Complex<T>; N],
    ) {
        // Registers hold up to four samples, and `multiply` needs one of two to finish.
        const { assert!(M.is_multiple_of(2)) }
        const { assert!(Self::ACTIVE && (M == Self::LEN || M >= 2 * Self::LEN - 1)) }
        let zero = Complex::new(T::zero(), T::zero());
        let powers = &Self::POWERS[..Self::LEN];
        let mut values = Buffer([const { MaybeUninit::uninit() }; M]);
        let mut longer;
        // The output holds the spectrum, unless padding makes that longer.
        let spectrum = match output.first_chunk_mut::<M>() {
            Some(spectrum) => spectrum,
            None => {
                longer = Buffer([zero; M]);
                &mut longer.0
            }
        };
        let (samples, padding) = values.0.split_at_mut(Self::LEN);
        gather(input, powers, samples);
        padding.fill(MaybeUninit::new(zero));
        // SAFETY: Both parts are initialized now.
        let values = unsafe { &mut *(&raw mut values.0).cast::<[Complex<T>; M]>() };
        forward(values, spectrum);
        // The inner DC bin already sums every sample except input[0].
        let dc = input[0] + spectrum[0];
        let kernel = T::rader_kernel::<N, M, INVERSE>();
        let at = multiply::<T, T::Simd>(spectrum, kernel.each_ref().map(|row| &row[..]), 0);
        multiply::<T, <T::Simd as SimdBackend<T>>::Narrow>(
            spectrum,
            kernel.each_ref().map(|row| &row[..]),
            at,
        );
        // A constant added to the DC bin reaches every result.
        spectrum[0] = spectrum[0] + input[0];
        forward(spectrum, values);
        output[0] = dc;
        output[1] = values[0];
        for (&at, &y) in powers[1..].iter().zip(&values[M - Self::LEN + 1..]) {
            output[at.get()] = y;
        }
    }
}

/// Multiplies whole registers of samples from `at` on by the rows of `spread`,
/// and returns where the rest starts.
#[inline(always)]
fn multiply<T: FftScalar, V: SimdBackend<T>>(
    x: &mut [Complex<T>],
    [re, im]: [&[Complex<T>]; 2],
    mut at: usize,
) -> usize {
    if V::LANES == 1 {
        for (x, (re, im)) in x[at..].iter_mut().zip(re.iter().zip(im)) {
            *x = Complex::new(
                mul_add(x.re, re.re, x.im * im.re),
                mul_add(x.im, re.im, x.re * im.im),
            );
        }
        return x.len();
    }
    let samples = V::LANES / 2;
    assert!(re.len() == x.len() && im.len() == x.len());
    while at + samples <= x.len() {
        // SAFETY: Complex<T> is a repr(C) pair, and all slices hold the samples.
        unsafe {
            let out = x.as_mut_ptr().add(at).cast();
            let v = V::load(out);
            let turned = v.swap_parts() * V::load(im.as_ptr().add(at).cast());
            V::store(out, v.mul_add(V::load(re.as_ptr().add(at).cast()), turned));
        }
        at += samples;
    }
    at
}

// One copy for both calls. Two inlined copies would share their butterfly
// closures, and LLVM then passes every register of those through memory.
#[inline(never)]
fn forward<T: FftScalar, const M: usize>(input: &[Complex<T>; M], output: &mut [Complex<T>; M]) {
    let run = const { crate::planner::kernel::<M, false, T>() };
    run(input, output)
}
