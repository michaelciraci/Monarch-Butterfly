//! Rader's algorithm: a prime transform as a cyclic convolution of length N - 1.
use crate::factors::{Below, generator, is_prime};
use crate::roots::Roots;
use crate::simd::{gather, mul_add};
use crate::{Complex, FftScalar, Vector};
use core::mem::MaybeUninit;

pub(crate) struct Rader<const N: usize, const INVERSE: bool>;

/// Aligned so that vectors never straddle two cache lines.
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

    /// The convolution kernel after an M-point transform, normalized. If M is above
    /// N - 1, the kernel wraps around the end.
    pub(crate) const fn spectrum<const M: usize>() -> [Complex<f64>; M] {
        let mut spectrum = [Complex::new(0.0, 0.0); M];
        let mut t = 0;
        while t < Self::LEN {
            let exponent = Self::POWERS[(Self::LEN - t) % Self::LEN].get();
            let outer = Roots::<N>::VALUES[exponent];
            let wi = if INVERSE { outer.im } else { -outer.im };
            let mut k = 0;
            while k < M {
                let bin = &mut spectrum[k];
                let inner = Roots::<M>::VALUES[(k * t) % M];
                bin.re += outer.re * inner.re + wi * inner.im;
                bin.im += wi * inner.re - outer.re * inner.im;
                if M > Self::LEN && t > 0 {
                    let inner = Roots::<M>::VALUES[(k * (M - Self::LEN + t)) % M];
                    bin.re += outer.re * inner.re + wi * inner.im;
                    bin.im += wi * inner.re - outer.re * inner.im;
                }
                k += 1;
            }
            t += 1;
        }
        let mut k = 0;
        while k < M {
            spectrum[k].re /= M as f64;
            spectrum[k].im /= M as f64;
            k += 1;
        }
        spectrum
    }

    // The second transform is forward too. Its results in reverse order are those of
    // the inverse.
    pub(crate) fn convolve<'a, T: FftScalar, const M: usize>(
        input: impl Fn(usize) -> &'a Complex<T>,
        output: &mut [Complex<T>; N],
    ) {
        let mut buffer = Buffer([const { MaybeUninit::uninit() }; M]);
        let values = Self::prepare(&input, &mut buffer);
        Self::finish(|| *input(0), values, output);
    }

    pub(crate) fn in_place<T: FftScalar, const M: usize>(data: &mut [Complex<T>; N]) {
        let mut buffer = Buffer([const { MaybeUninit::uninit() }; M]);
        let values = Self::prepare(|i| &data[i], &mut buffer);
        // All other samples are in the buffer, so the spectrum can overwrite them.
        let first = data[0];
        Self::finish(|| first, values, data);
    }

    #[inline(always)]
    fn prepare<'a, T: FftScalar, const M: usize>(
        input: impl Fn(usize) -> &'a Complex<T>,
        buffer: &mut Buffer<MaybeUninit<Complex<T>>, M>,
    ) -> &mut [Complex<T>; M] {
        const { assert!(Self::ACTIVE && (M == Self::LEN || M >= 2 * Self::LEN - 1)) }
        let (samples, padding) = buffer.0.split_at_mut(Self::LEN);
        gather(input, &Self::POWERS[..Self::LEN], samples);
        padding.fill(MaybeUninit::new(Complex::new(T::zero(), T::zero())));
        // SAFETY: Both parts are initialized now.
        unsafe { &mut *(&raw mut buffer.0).cast() }
    }

    #[inline(always)]
    fn finish<T: FftScalar, const M: usize>(
        first: impl Fn() -> Complex<T>,
        values: &mut [Complex<T>; M],
        output: &mut [Complex<T>; N],
    ) {
        // So that multiply leaves no rest.
        const { assert!(M.is_multiple_of(2)) }
        let powers = &Self::POWERS[..Self::LEN];
        let mut longer;
        // The output holds the spectrum if it fits.
        let spectrum = match output.first_chunk_mut::<M>() {
            Some(spectrum) => spectrum,
            None => {
                longer = Buffer([Complex::new(T::zero(), T::zero()); M]);
                &mut longer.0
            }
        };
        forward(values, spectrum);
        let dc = first() + spectrum[0];
        let kernel = T::rader_kernel::<N, M, INVERSE>();
        let at = multiply::<T, T::Simd>(spectrum, kernel.each_ref().map(|row| &row[..]), 0);
        multiply::<T, <T::Simd as Vector<T>>::Narrow>(
            spectrum,
            kernel.each_ref().map(|row| &row[..]),
            at,
        );
        // A constant added to the DC bin reaches every result.
        spectrum[0] = spectrum[0] + first();
        forward(spectrum, values);
        output[0] = dc;
        output[1] = values[0];
        for (&at, &y) in powers[1..].iter().zip(&values[M - Self::LEN + 1..]) {
            output[at.get()] = y;
        }
    }
}

/// Multiplies whole registers of samples from `at` on, and returns where the rest
/// starts.
#[inline(always)]
fn multiply<T: FftScalar, V: Vector<T>>(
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

// Not inlined. Two inlined copies are up to twice as slow.
#[inline(never)]
fn forward<T: FftScalar, const M: usize>(input: &[Complex<T>; M], output: &mut [Complex<T>; M]) {
    let run = const { crate::planner::kernel::<M, false, T>() };
    run(input, output)
}
