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
/// Every call counts towards the evaluation limit of the compiler, so this uses
/// `as` casts and takes the size from a constant.
pub(crate) const fn round<T: FftScalar>(value: f64) -> T {
    let single = value as f32;
    // SAFETY: `FftScalar` is sealed. Its only types are f32 and f64, so the size
    // identifies T.
    unsafe {
        match const { size_of::<T>() } {
            4 => *(&raw const single as *const T),
            8 => *(&raw const value as *const T),
            _ => unreachable!(),
        }
    }
}

/// `-value` for const evaluation, like `round`.
pub(crate) const fn negated<T: FftScalar>(mut value: T) -> T {
    let bits = &raw mut value;
    // SAFETY: As for `round`.
    unsafe {
        match const { size_of::<T>() } {
            4 => *(bits as *mut f32) *= -1.0,
            8 => *(bits as *mut f64) *= -1.0,
            _ => unreachable!(),
        }
    }
    value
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

/// A root in two rows, for products of interleaved samples without shuffles or
/// sign changes: `x * w` is `x * row[0] + swapped(x) * row[1]`, part by part.
pub(crate) const fn spread<T: FftScalar>(w: Complex<T>) -> [Complex<T>; 2] {
    [
        Complex { re: w.re, im: w.re },
        Complex {
            re: negated(w.im),
            im: w.im,
        },
    ]
}

/// `spread` for a whole table, one array per row.
pub(crate) const fn spread_all<T: FftScalar, const N: usize>(
    roots: &[Complex<T>; N],
) -> [[Complex<T>; N]; 2] {
    let mut out = [*roots; 2];
    let mut i = 0;
    while i < N {
        [out[0][i], out[1][i]] = spread(roots[i]);
        i += 1;
    }
    out
}

/// Roots with the sign of the direction, so that no kernel applies it.
pub(crate) const fn directed<T: FftScalar, const N: usize, const INVERSE: bool>(
    mut roots: [Complex<T>; N],
) -> [Complex<T>; N] {
    let mut i = 0;
    while i < N && !INVERSE {
        roots[i].im = negated(roots[i].im);
        i += 1;
    }
    roots
}

/// Fills `out` with the first `count` roots of order n. Symmetry leaves an
/// eighth to compute if n is a multiple of 4. Trigonometry takes many steps,
/// which the compiler limits per constant.
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
pub(crate) const fn fill_roots(out: &mut [Complex<f64>], count: usize, n: usize) {
    let mut k = 0;
    while k < count {
        out[k] = if 2 * k > n {
            let w = out[n - k];
            Complex {
                re: w.re,
                im: -w.im,
            }
        } else if n.is_multiple_of(2) && 4 * k > n {
            let w = out[n / 2 - k];
            Complex {
                re: -w.re,
                im: w.im,
            }
        } else if n.is_multiple_of(4) && 8 * k > n {
            let w = out[n / 4 - k];
            Complex { re: w.im, im: w.re }
        } else {
            let angle = core::f64::consts::TAU * k as f64 / n as f64;
            Complex {
                re: trig_const::cos(angle),
                im: trig_const::sin(angle),
            }
        };
        k += 1;
    }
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
