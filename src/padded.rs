//! Bluestein with a smooth internal convolution length. The public FFT
//! limit stays at 200. Only exact Rader lengths of the form 2 * large prime
//! are in this study.
use super::{interleaved, is_prime, Bluestein, Complex, FftRoots, Roots};

pub(super) const fn length(n: usize) -> Option<usize> {
    if n < 83 || !is_prime(n) || !is_prime((n - 1) / 2) {
        return None;
    }
    let needed = 2 * n - 1;
    if needed <= 180 {
        Some(180)
    } else if needed <= 216 {
        Some(216)
    } else if needed <= 360 {
        Some(360)
    } else {
        None
    }
}

pub(super) fn apply<T: FftRoots<M>, const N: usize, const INVERSE: bool, const M: usize>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    const { assert!(M >= 2 * N - 1 && interleaved::supports(M)) }
    let chirp = &Bluestein::<N, INVERSE>::CHIRP;
    // The mirrored conjugate chirp has an even spectrum. Pair opposite
    // terms into a cosine and fold the inverse FFT scale into this table.
    let kernel = &const {
        let mut table = [Complex::new(0.0, 0.0); M];
        let mut k = 0;
        while k <= M / 2 {
            let mut re = 1.0;
            let mut im = 0.0;
            let mut i = 1;
            while i < N {
                let c = Bluestein::<N, INVERSE>::CHIRP[i];
                let w = 2.0 * Roots::<M>::VALUES[(i * k) % M].re;
                re += c.re * w;
                im -= c.im * w;
                i += 1;
            }
            table[k] = Complex::new(re / M as f64, im / M as f64);
            if k > 0 {
                table[M - k] = table[k];
            }
            k += 1;
        }
        table
    };
    let zero = Complex::new(T::zero(), T::zero());
    let mut values = [zero; M];
    let mut spectrum = [zero; M];
    values[..N].copy_from_slice(input);
    interleaved::multiply_spectrum(&mut values[..N], &chirp[..N]);
    interleaved::apply::<T, M, false, false>(&values, &mut spectrum);
    interleaved::multiply_spectrum(&mut spectrum, kernel);
    interleaved::apply::<T, M, true, false>(&spectrum, &mut values);
    output.copy_from_slice(&values[..N]);
    interleaved::multiply_spectrum(output, &chirp[..N]);
}

#[test]
fn padding_scope() {
    for n in 1..=crate::MAX_LEN {
        assert_eq!(
            length(n),
            match n {
                83 => Some(180),
                107 => Some(216),
                167 | 179 => Some(360),
                _ => None,
            }
        );
    }
}
