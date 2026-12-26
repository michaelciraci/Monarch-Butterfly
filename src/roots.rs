//! Root tables of every length, computed at compile time.
use crate::{Complex, FftScalar};

/// The N-th roots of unity in a scalar type, for every length and scalar.
#[doc(hidden)]
pub trait FftRoots<const N: usize>: FftScalar {
    const VALUES: [Complex<Self>; N];
    /// Real parts stored contiguously for vector twiddle loads.
    const ROOT_RE: [Self; N];
    /// Imaginary parts stored contiguously for vector twiddle loads.
    const ROOT_IM: [Self; N];
}

impl<T: FftScalar, const N: usize> FftRoots<N> for T {
    const VALUES: [Complex<T>; N] = round_all(&Roots::<N>::VALUES);

    const ROOT_RE: [T; N] = {
        let mut values = [round(0.0); N];
        let mut i = 0;
        while i < N {
            values[i] = round(Roots::<N>::VALUES[i].re);
            i += 1;
        }
        values
    };

    const ROOT_IM: [T; N] = {
        let mut values = [round(0.0); N];
        let mut i = 0;
        while i < N {
            values[i] = round(Roots::<N>::VALUES[i].im);
            i += 1;
        }
        values
    };
}

/// `FftScalar::from_f64` for const evaluation, which cannot call trait methods.
pub(crate) const fn round<T: FftScalar>(value: f64) -> T {
    let single = value as f32;
    // SAFETY: `FftScalar` is sealed. Its only types are f32 and f64, so the size
    // identifies T.
    unsafe {
        match size_of::<T>() {
            4 => *(&raw const single).cast::<T>(),
            8 => *(&raw const value).cast::<T>(),
            _ => unreachable!(),
        }
    }
}

pub(crate) const fn round_all<T: FftScalar, const N: usize>(
    values: &[Complex<f64>; N],
) -> [Complex<T>; N] {
    let mut out = [Complex::new(round(0.0), round(0.0)); N];
    let mut i = 0;
    while i < N {
        out[i] = Complex::new(round(values[i].re), round(values[i].im));
        i += 1;
    }
    out
}

#[inline(always)]
pub(crate) fn scalar_twiddle<const N: usize, const INVERSE: bool, T: FftRoots<N>>(
    power: usize,
) -> Complex<T> {
    let index = power % N;
    Complex::new(
        <T as FftRoots<N>>::ROOT_RE[index],
        if INVERSE {
            <T as FftRoots<N>>::ROOT_IM[index]
        } else {
            -<T as FftRoots<N>>::ROOT_IM[index]
        },
    )
}

// Roots are computed at compile time. The direction only changes their sign.
pub(crate) struct Roots<const N: usize>;

impl<const N: usize> Roots<N> {
    pub(crate) const VALUES: [Complex<f64>; N] = {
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
