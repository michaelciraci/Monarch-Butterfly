//! Root tables of every length, computed at compile time.
use crate::{Complex, FftScalar};

/// The N-th roots of unity in a scalar type, for every length and scalar.
pub(crate) trait FftRoots<const N: usize>: FftScalar {
    const VALUES: [Complex<Self>; N];
}

impl<T: FftScalar, const N: usize> FftRoots<N> for T {
    const VALUES: [Complex<T>; N] = round_all(&Roots::<N>::VALUES);
}

/// Converts a coefficient. Const evaluation cannot call trait methods.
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
/// eighth to compute if n is a multiple of 4. That is more accurate, since
/// small angles round less and quarter turns are exact. It also takes fewer
/// steps, which the compiler limits per constant.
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
    let root = <T as FftRoots<N>>::VALUES[power % N];
    if INVERSE { root } else { root.conj() }
}

// Roots are computed at compile time. The direction only changes their sign.
pub(crate) struct Roots<const N: usize>;

impl<const N: usize> Roots<N> {
    pub(crate) const VALUES: [Complex<f64>; N] = {
        const { assert!(N >= 1, "FFT root table requires N >= 1") };
        let mut roots = [Complex::new(0.0, 0.0); N];
        fill_roots(&mut roots, N, N);
        roots
    };
}

#[test]
fn roots_are_accurate() {
    fn check<const N: usize>() {
        for (k, root) in Roots::<N>::VALUES.iter().enumerate() {
            // The distance to the nearest quarter turn keeps the angle small.
            let quarter = (4 * k + N / 2) / N;
            let rest = (4 * k) as f64 - (quarter * N) as f64;
            let angle = core::f64::consts::FRAC_PI_2 * rest / N as f64;
            let (sin, cos) = num_traits::Float::sin_cos(angle);
            let [re, im] = [[cos, sin], [-sin, cos], [-cos, -sin], [sin, -cos]][quarter % 4];
            let error = (root.re - re).abs().max((root.im - im).abs());
            assert!(error <= 3.0 * f64::EPSILON, "root {k} of {N}: {error:e}");
            // Quarter turns have no error at all.
            assert!(rest != 0.0 || error == 0.0, "root {k} of {N}");
        }
    }
    check::<1>();
    check::<2>();
    check::<12>();
    check::<31>();
    check::<97>();
    check::<128>();
    check::<199>();
    check::<200>();
}
