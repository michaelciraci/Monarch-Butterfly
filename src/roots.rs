//! Tables of roots of unity.
use crate::{Complex, FftScalar};
use core::mem::transmute_copy;

pub(crate) trait FftRoots<const N: usize>: FftScalar {
    const VALUES: [Complex<Self>; N];
}

impl<T: FftScalar, const N: usize> FftRoots<N> for T {
    const VALUES: [Complex<T>; N] = round_all(&Roots::<N>::VALUES);
}

// Unsafe until const traits are stable.
pub(crate) const fn round<T: FftScalar>(value: f64) -> T {
    // SAFETY: `FftScalar` is only f32 or f64, so the size identifies T.
    unsafe {
        if size_of::<T>() == 4 {
            transmute_copy(&(value as f32))
        } else {
            transmute_copy(&value)
        }
    }
}

pub(crate) const fn negated<T: FftScalar>(value: T) -> T {
    // SAFETY: As for `round`.
    unsafe {
        if size_of::<T>() == 4 {
            transmute_copy(&-transmute_copy::<T, f32>(&value))
        } else {
            transmute_copy(&-transmute_copy::<T, f64>(&value))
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

/// A root in two rows, so that `x * w` is `x * row[0] + swapped(x) * row[1]`
/// without sign changes.
pub(crate) const fn spread<T: FftScalar>(w: Complex<T>) -> [Complex<T>; 2] {
    [
        Complex { re: w.re, im: w.re },
        Complex {
            re: negated(w.im),
            im: w.im,
        },
    ]
}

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

/// Fills `out` with the n roots of order n. Symmetry improves accuracy and compile time.
pub(crate) const fn fill_roots(out: &mut [Complex<f64>], n: usize) {
    let mut k = 0;
    while k < n {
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
    let root = <T as FftRoots<N>>::VALUES[power % N];
    if INVERSE { root } else { root.conj() }
}

pub(crate) struct Roots<const N: usize>;

impl<const N: usize> Roots<N> {
    pub(crate) const VALUES: [Complex<f64>; N] = {
        const { assert!(N >= 1, "FFT root table requires N >= 1") };
        let mut roots = [Complex::new(0.0, 0.0); N];
        fill_roots(&mut roots, N);
        roots
    };
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roots_are_accurate() {
        fn check<const N: usize>() {
            for (k, root) in Roots::<N>::VALUES.iter().enumerate() {
                let angle = core::f64::consts::TAU * k as f64 / N as f64;
                assert!((root - Complex::from_polar(1.0, angle)).norm() < 2e-15);
                // Every quarter turn is exact.
                assert!(!(4 * k).is_multiple_of(N) || root.re * root.im == 0.0);
            }
        }
        check::<1>();
        check::<12>();
        check::<128>();
        check::<199>();
    }
}
