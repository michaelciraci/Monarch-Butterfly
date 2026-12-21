//! Experimental Bluestein and Rader convolutions. Only the inner FFT
//! exceeds the public length limit.
use super::Row;
use crate::{interleaved, Complex, FftRoots, Roots};

pub(crate) const fn length(n: usize) -> Option<usize> {
    match n {
        167 | 173 | 179 if cfg!(feature = "planner-audit-padded-384") => Some(384),
        167 | 173 | 179 => Some(360),
        _ => None,
    }
}

struct Bluestein<const N: usize, const INVERSE: bool, const M: usize>;

impl<const N: usize, const INVERSE: bool, const M: usize> Bluestein<N, INVERSE, M> {
    const CHIRP: [Complex<f64>; N] = {
        let mut values = [Complex::new(0.0, 0.0); N];
        let mut i = 0;
        while i < N {
            let phase = (i * i) % (2 * N);
            let angle = core::f64::consts::PI * phase as f64 / N as f64;
            let sign = if INVERSE { 1.0 } else { -1.0 };
            values[i] = Complex::new(trig_const::cos(angle), sign * trig_const::sin(angle));
            i += 1;
        }
        values
    };

    // The mirrored conjugate chirp has an even spectrum. Pair opposite
    // terms into a cosine and fold the inverse FFT scale into this table.
    const KERNEL: [Complex<f64>; M] = {
        let mut table = [Complex::new(0.0, 0.0); M];
        let mut k = 0;
        while k <= M / 2 {
            let mut re = 1.0;
            let mut im = 0.0;
            let mut i = 1;
            while i < N {
                let c = Self::CHIRP[i];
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
}

const fn kernel<const N: usize, const INV: bool, const M: usize>() -> [Complex<f64>; M] {
    #[cfg(feature = "planner-audit-linear-rader")]
    if length(N).is_some() {
        return crate::Rader::<N, INV>::padded_kernel::<M>();
    }
    Bluestein::<N, INV, M>::KERNEL
}

// Round only after computing the normalized spectrum in f64.
pub(crate) trait Coefficients<const N: usize, const INV: bool, const M: usize>:
    Sized
{
    const CHIRP: [Complex<Self>; N];
    const KERNEL: [Complex<Self>; M];
}

const fn rounded<const L: usize>(table: [Complex<f64>; L]) -> [Complex<f32>; L] {
    let mut out = [Complex::new(0.0, 0.0); L];
    let mut i = 0;
    while i < L {
        out[i] = Complex::new(table[i].re as f32, table[i].im as f32);
        i += 1;
    }
    out
}

impl<const N: usize, const INV: bool, const M: usize> Coefficients<N, INV, M> for f32 {
    const CHIRP: [Complex<Self>; N] = rounded(Bluestein::<N, INV, M>::CHIRP);
    const KERNEL: [Complex<Self>; M] = rounded(kernel::<N, INV, M>());
}

impl<const N: usize, const INV: bool, const M: usize> Coefficients<N, INV, M> for f64 {
    const CHIRP: [Complex<Self>; N] = Bluestein::<N, INV, M>::CHIRP;
    const KERNEL: [Complex<Self>; M] = kernel::<N, INV, M>();
}

// Fuse chirp multiplication with the copies into and out of padded storage.
#[inline(always)]
fn chirp_copy<T: crate::FftScalar>(
    src: &[Complex<T>],
    dst: &mut [Complex<T>],
    chirp: &[Complex<T>],
) {
    for ((xs, ys), ks) in src.chunks(4).zip(dst.chunks_mut(4)).zip(chirp.chunks(4)) {
        let x = Row(core::array::from_fn(|i| xs[i % xs.len()]));
        let roots = core::array::from_fn(|i| ks[i % ks.len()]);
        ys.copy_from_slice(&x.mul_roots(roots).0[..ys.len()]);
    }
}

pub(crate) fn apply<
    T: FftRoots<M> + Coefficients<N, INVERSE, M>,
    const N: usize,
    const INVERSE: bool,
    const M: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    const { assert!(M >= 2 * N - 1 && interleaved::supports(M)) }
    #[cfg(feature = "planner-audit-linear-rader")]
    if const { length(N).is_some() } {
        return crate::Rader::<N, INVERSE>::padded(input, output, &T::KERNEL);
    }
    let zero = Complex::new(T::zero(), T::zero());
    let mut values = [zero; M];
    let mut spectrum = [zero; M];
    let chirp = &Bluestein::<N, INVERSE, M>::CHIRP;
    if cfg!(feature = "planner-audit-padded-fused") {
        chirp_copy(input, &mut values[..N], &T::CHIRP);
    } else {
        values[..N].copy_from_slice(input);
        interleaved::multiply_spectrum(&mut values[..N], chirp, T::from_f64);
    }
    interleaved::apply::<T, M, false, false>(&values, &mut spectrum);
    if cfg!(feature = "planner-audit-padded-fused") {
        interleaved::multiply_spectrum(&mut spectrum, &T::KERNEL, core::convert::identity);
    } else {
        interleaved::multiply_spectrum(
            &mut spectrum,
            &Bluestein::<N, INVERSE, M>::KERNEL,
            T::from_f64,
        );
    }
    interleaved::apply::<T, M, true, false>(&spectrum, &mut values);
    if cfg!(feature = "planner-audit-padded-fused") {
        chirp_copy(&values[..N], output, &T::CHIRP);
    } else {
        output.copy_from_slice(&values[..N]);
        interleaved::multiply_spectrum(output, chirp, T::from_f64);
    }
}

#[test]
fn padding_scope() {
    for n in 1..=crate::MAX_LEN {
        let expected = if cfg!(feature = "planner-audit-padded-384") {
            384
        } else {
            360
        };
        assert_eq!(length(n), matches!(n, 167 | 173 | 179).then_some(expected));
    }
}
