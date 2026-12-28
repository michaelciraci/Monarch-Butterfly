//! The const evaluated transform of a convolution kernel.
use crate::Complex;
use crate::roots::fill_roots;

// Room for the power of two above 2N.
type Padded<const N: usize> = [[Complex<f64>; N]; 4];

/// Forward transform of the first `len` samples with Bluestein's algorithm.
pub(super) const fn spectrum<const N: usize>(
    mut x: [Complex<f64>; N],
    len: usize,
) -> [Complex<f64>; N] {
    let size = (2 * len).next_power_of_two();
    let mut roots: Padded<N> = [[Complex::ZERO; N]; 4];
    let mut a: Padded<N> = [[Complex::ZERO; N]; 4];
    let mut b: Padded<N> = [[Complex::ZERO; N]; 4];
    let (roots, a, b) = (
        roots.as_flattened_mut(),
        a.as_flattened_mut(),
        b.as_flattened_mut(),
    );
    // The chirp at i is the root at i^2 over 2 * len.
    let mut chirp = [Complex::ZERO; N];
    fill_roots(roots, 2 * len, 2 * len);
    let (mut i, mut square) = (0, 0);
    while i < len {
        let w = roots[square];
        chirp[i] = conj(w);
        a[i] = product(x[i], chirp[i]);
        b[i] = w;
        if i > 0 {
            b[size - i] = w;
        }
        square = (square + 2 * i + 1) % (2 * len);
        i += 1;
    }
    fill_roots(roots, size, size);
    forward(a, roots, size);
    forward(b, roots, size);
    let mut i = 0;
    while i < size {
        a[i] = product(a[i], b[i]);
        i += 1;
    }
    backward(a, roots, size);
    let mut i = 0;
    while i < len {
        let v = product(a[i], chirp[i]);
        x[i] = Complex {
            re: v.re / size as f64,
            im: v.im / size as f64,
        };
        i += 1;
    }
    x
}

// The compiler limits the calls and iterations of a constant. So the next two
// functions join two radix-2 stages per loop, without calls.

/// Transform of `size` samples, a power of two, into bit-reversed order. `roots`
/// are those of the inverse.
const fn forward(x: &mut [Complex<f64>], roots: &[Complex<f64>], size: usize) {
    let mut len = size;
    while len >= 4 {
        let (quarter, step) = (len / 4, size / len);
        let mut k = 0;
        while k < quarter {
            let (u, v, w) = (roots[k * step], roots[2 * k * step], roots[3 * k * step]);
            let mut i = k;
            while i < size {
                let (a, b) = (x[i], x[i + quarter]);
                let (c, d) = (x[i + 2 * quarter], x[i + 3 * quarter]);
                let (sum_re, sum_im) = (a.re + c.re, a.im + c.im);
                let (diff_re, diff_im) = (a.re - c.re, a.im - c.im);
                let (other_re, other_im) = (b.re + d.re, b.im + d.im);
                let (turn_re, turn_im) = (b.im - d.im, d.re - b.re);
                x[i] = Complex {
                    re: sum_re + other_re,
                    im: sum_im + other_im,
                };
                let (re, im) = (sum_re - other_re, sum_im - other_im);
                x[i + quarter] = Complex {
                    re: re * v.re + im * v.im,
                    im: im * v.re - re * v.im,
                };
                let (re, im) = (diff_re + turn_re, diff_im + turn_im);
                x[i + 2 * quarter] = Complex {
                    re: re * u.re + im * u.im,
                    im: im * u.re - re * u.im,
                };
                let (re, im) = (diff_re - turn_re, diff_im - turn_im);
                x[i + 3 * quarter] = Complex {
                    re: re * w.re + im * w.im,
                    im: im * w.re - re * w.im,
                };
                i += len;
            }
            k += 1;
        }
        len /= 4;
    }
    if len == 2 {
        pairs(x, size);
    }
}

/// The inverse of `forward`, times `size`.
const fn backward(x: &mut [Complex<f64>], roots: &[Complex<f64>], size: usize) {
    let mut len = 4;
    if !size.trailing_zeros().is_multiple_of(2) {
        pairs(x, size);
        len = 8;
    }
    while len <= size {
        let (quarter, step) = (len / 4, size / len);
        let mut k = 0;
        while k < quarter {
            let (u, v, w) = (roots[k * step], roots[2 * k * step], roots[3 * k * step]);
            let mut i = k;
            while i < size {
                let a = x[i];
                let (b, c, d) = (x[i + quarter], x[i + 2 * quarter], x[i + 3 * quarter]);
                let (b_re, b_im) = (b.re * v.re - b.im * v.im, b.re * v.im + b.im * v.re);
                let (c_re, c_im) = (c.re * u.re - c.im * u.im, c.re * u.im + c.im * u.re);
                let (d_re, d_im) = (d.re * w.re - d.im * w.im, d.re * w.im + d.im * w.re);
                let (sum_re, sum_im) = (a.re + b_re, a.im + b_im);
                let (diff_re, diff_im) = (a.re - b_re, a.im - b_im);
                let (other_re, other_im) = (c_re + d_re, c_im + d_im);
                let (turn_re, turn_im) = (d_im - c_im, c_re - d_re);
                x[i] = Complex {
                    re: sum_re + other_re,
                    im: sum_im + other_im,
                };
                x[i + quarter] = Complex {
                    re: diff_re + turn_re,
                    im: diff_im + turn_im,
                };
                x[i + 2 * quarter] = Complex {
                    re: sum_re - other_re,
                    im: sum_im - other_im,
                };
                x[i + 3 * quarter] = Complex {
                    re: diff_re - turn_re,
                    im: diff_im - turn_im,
                };
                i += len;
            }
            k += 1;
        }
        len *= 4;
    }
}

/// Transforms of two adjacent samples.
const fn pairs(x: &mut [Complex<f64>], size: usize) {
    let mut i = 0;
    while i < size {
        let (a, b) = (x[i], x[i + 1]);
        x[i] = Complex {
            re: a.re + b.re,
            im: a.im + b.im,
        };
        x[i + 1] = Complex {
            re: a.re - b.re,
            im: a.im - b.im,
        };
        i += 2;
    }
}

const fn conj(a: Complex<f64>) -> Complex<f64> {
    Complex {
        re: a.re,
        im: -a.im,
    }
}

const fn product(a: Complex<f64>, b: Complex<f64>) -> Complex<f64> {
    Complex {
        re: a.re * b.re - a.im * b.im,
        im: a.re * b.im + a.im * b.re,
    }
}
