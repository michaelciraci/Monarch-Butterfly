//! Rader's algorithm: a prime transform as a cyclic convolution of length N - 1.
use crate::factors::{Below, generator, is_prime};
use crate::primes::Column;
use crate::roots::Roots;
use crate::simd::{parts, parts_mut};
use crate::{Complex, FftScalar, Vector};
use core::mem::MaybeUninit;

pub(crate) struct Rader<const N: usize, const INVERSE: bool>;

/// The length of a padded convolution for the prime n. Multiples of 48 have fast kernels.
pub(crate) const fn padded_len(n: usize) -> usize {
    let shortest = 2 * n - 3;
    shortest.next_multiple_of(48)
}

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
    pub(crate) fn convolve<T: FftScalar, const LEN: usize, const COUNT: usize, const M: usize>(
        input: Column<'_, T, N, LEN>,
        output: &mut [Complex<T>; N],
    ) {
        const {
            assert!(Self::ACTIVE);
            assert!(COUNT == Self::LEN);
            assert!(M == COUNT || M >= 2 * COUNT - 1);
        }
        // So that multiply leaves no rest.
        const { assert!(M.is_multiple_of(2)) }
        let powers = const { Self::POWERS.first_chunk::<COUNT>().unwrap() };
        let mut buffer = Buffer([const { MaybeUninit::uninit() }; M]);
        let (samples, padding) = buffer.0.split_first_chunk_mut::<COUNT>().unwrap();
        input.gather(powers, samples);
        padding.fill(MaybeUninit::new(Complex::new(T::zero(), T::zero())));
        // SAFETY: Both parts are initialized now.
        let values: &mut [Complex<T>; M] = unsafe { &mut *(&raw mut buffer.0).cast() };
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
        let first = *input.get(const { Below::new(0) });
        let dc = first + spectrum[0];
        let kernel = T::rader_kernel::<N, M, INVERSE>();
        let at = multiply::<T, T::Simd, M>(spectrum, kernel, 0);
        multiply::<T, <T::Simd as Vector<T>>::Narrow, M>(spectrum, kernel, at);
        // A constant added to the DC bin reaches every result.
        spectrum[0] = spectrum[0] + first;
        forward(spectrum, values);
        output[0] = dc;
        output[1] = values[0];
        for (&at, &y) in powers[1..].iter().zip(&values[M - COUNT + 1..]) {
            output[at.get()] = y;
        }
    }
}

/// Multiplies whole registers of samples from `at` on, and returns where the rest
/// starts.
#[inline(always)]
fn multiply<T: FftScalar, V: Vector<T>, const M: usize>(
    x: &mut [Complex<T>; M],
    [re, im]: &[[Complex<T>; M]; 2],
    mut at: usize,
) -> usize {
    if V::LANES == 1 {
        for (x, (re, im)) in x[at..].iter_mut().zip(re.iter().zip(im)) {
            *x = Complex::new(
                x.re.fused_mul_add(re.re, x.im * im.re),
                x.im.fused_mul_add(re.im, x.re * im.im),
            );
        }
        M
    } else {
        let samples = V::LANES / 2;
        while at + samples <= M {
            let out = parts_mut(&mut x[at..]);
            let v = V::load(out);
            let turned = v.swap_parts() * V::load(parts(&im[at..]));
            V::store(out, v.mul_add(V::load(parts(&re[at..])), turned));
            at += samples;
        }
        at
    }
}

// Not inlined. Two inlined copies are up to twice as slow.
#[inline(never)]
fn forward<T: FftScalar, const M: usize>(input: &[Complex<T>; M], output: &mut [Complex<T>; M]) {
    let run = const { crate::planner::kernel::<M, false, T>() };
    run(input, output)
}
