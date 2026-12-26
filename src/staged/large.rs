//! Rader's algorithm for primes above `MAX_LEN`, inside the output buffer.
//!
//! A transform of prime length P is a cyclic convolution of length M = P - 1.
//! Both of its M-point transforms are the same forward staged FFT, run in
//! place on samples that are already in block order. The permutations between
//! steps follow their cycles, so nothing needs storage beyond the P output
//! samples. M can have a large prime factor itself, which nests these steps.
//!
//! Lengths here are values, because stable Rust cannot name P - 1 as a const
//! argument. Arrays have the length N of the whole transform instead.
use crate::factors::generator;
use crate::roots::fill_roots;
use crate::{Complex, FftScalar};

// Marks the last position of each cycle.
const END: u32 = 1 << 31;

/// Moves samples within a buffer, scaling each one. Every listed position
/// receives the sample from the next one, and the last closes its cycle.
struct Moves<T, const N: usize> {
    positions: [u32; N],
    factors: [Complex<T>; N],
}

impl<T: FftScalar, const N: usize> Moves<T, N> {
    #[inline(always)]
    fn run<const SCALE: bool>(&self, data: &mut [Complex<T>]) {
        let moves = self.positions.iter().zip(&self.factors).take(data.len());
        let mut hole = 0;
        let mut first = None;
        let mut factor = Complex::new(T::zero(), T::zero());
        let scaled = |x: Complex<T>, w: Complex<T>| {
            if SCALE {
                Complex::new(
                    x.re.algebraic_mul(w.re)
                        .algebraic_sub(x.im.algebraic_mul(w.im)),
                    x.re.algebraic_mul(w.im)
                        .algebraic_add(x.im.algebraic_mul(w.re)),
                )
            } else {
                x
            }
        };
        for (&entry, &w) in moves {
            let at = (entry & !END) as usize;
            // The first sample of a cycle is overwritten before its use.
            let start = match first {
                None => data[at],
                Some(start) => {
                    data[hole] = scaled(data[at], factor);
                    start
                }
            };
            (hole, factor) = (at, w);
            first = if entry & END != 0 {
                data[at] = scaled(start, w);
                None
            } else {
                Some(start)
            };
        }
    }
}

/// Positions in the order `Moves` visits them, for `to[i] = from[source[i]]`.
const fn cycles<const N: usize>(source: &[usize; N], len: usize) -> [u32; N] {
    let mut out = [0; N];
    let mut seen = [false; N];
    let (mut count, mut start) = (0, 0);
    while start < len {
        if !seen[start] {
            let mut i = start;
            while !seen[i] {
                seen[i] = true;
                out[count] = i as u32;
                count += 1;
                i = source[i];
            }
            out[count - 1] |= END;
        }
        start += 1;
    }
    out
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

const ZERO: Complex<f64> = Complex { re: 0.0, im: 0.0 };

// Four rows hold the power of two above 2N.
type Padded<const N: usize> = [[Complex<f64>; N]; 4];

// The compiler rejects constants that take too many steps, counting calls and
// loop iterations. So the two transforms below join two radix-2 stages per
// loop and have no calls inside.

/// Transform of `size` samples, a power of two, into bit-reversed order.
/// `roots` has those of the inverse.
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
                // The other difference, times -i.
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
                // The other difference, times i.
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

/// Forward transform of the first `len` samples with Bluestein's algorithm,
/// which takes the compiler about as long for any length.
const fn spectrum<const N: usize>(mut x: [Complex<f64>; N], len: usize) -> [Complex<f64>; N] {
    let size = (2 * len).next_power_of_two();
    let mut roots: Padded<N> = [[ZERO; N]; 4];
    let mut a: Padded<N> = [[ZERO; N]; 4];
    let mut b: Padded<N> = [[ZERO; N]; 4];
    let (roots, a, b) = (
        roots.as_flattened_mut(),
        a.as_flattened_mut(),
        b.as_flattened_mut(),
    );
    // The chirp at i is the root at i^2 over 2 * len.
    let mut chirp = [ZERO; N];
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

/// Everything but the inner FFT, in double precision.
pub(super) struct Schedule<const N: usize> {
    /// The input sample that each position starts with.
    pub(super) load: [u32; N],
    product: [u32; N],
    pub(super) factors: [Complex<f64>; N],
    finish: [u32; N],
}

/// `order` gives the sample that the inner FFT expects at each position.
pub(super) const fn schedule<const N: usize>(
    p: usize,
    order: &[u32; N],
    inverse: bool,
) -> Schedule<N> {
    if p < 3 {
        // Unused levels of nesting.
        return Schedule {
            load: [0; N],
            product: [0; N],
            factors: [ZERO; N],
            finish: [0; N],
        };
    }
    let m = p - 1;
    let g = generator(p);
    let mut powers = [0; N];
    let mut kernel = [ZERO; N];
    let mut roots = [ZERO; N];
    fill_roots(&mut roots, p, p);
    let (mut i, mut value) = (0, 1);
    while i < m {
        powers[i] = value;
        // The kernel at -i is the root at g^i. Samples are roots over M, which
        // normalizes the inverse inner transform.
        let w = roots[value];
        let im = if inverse { w.im } else { -w.im };
        kernel[(m - i) % m] = Complex {
            re: w.re / m as f64,
            im: im / m as f64,
        };
        value = value * g % p;
        i += 1;
    }
    let bins = spectrum(kernel, m);
    let mut load = [0; N];
    let mut source = [0; N];
    let mut finish = [0; N];
    let mut i = 0;
    while i < m {
        load[i + 1] = powers[order[i] as usize] as u32;
        source[i] = order[i] as usize;
        // A forward transform in place of the inverse reverses the result, so
        // position i holds the bin at g^i.
        finish[powers[i] - 1] = i;
        i += 1;
    }
    let product = cycles(&source, m);
    let mut factors = [ZERO; N];
    let mut i = 0;
    while i < m {
        factors[i] = bins[source[(product[i] & !END) as usize]];
        i += 1;
    }
    Schedule {
        load,
        product,
        factors,
        finish: cycles(&finish, m),
    }
}

pub struct Convolution<T: 'static, const N: usize> {
    product: Moves<T, N>,
    finish: Moves<T, N>,
    /// The inner FFT, in place on samples in block order.
    inner: fn(&mut [Complex<T>]),
}

impl<T: FftScalar, const N: usize> Convolution<T, N> {
    /// `factors` are those of the schedule, rounded to T.
    pub(super) const fn new(
        schedule: &Schedule<N>,
        factors: [Complex<T>; N],
        inner: fn(&mut [Complex<T>]),
    ) -> Self {
        Self {
            product: Moves {
                positions: schedule.product,
                factors,
            },
            finish: Moves {
                positions: schedule.finish,
                factors,
            },
            inner,
        }
    }

    /// Transform a prime number of samples that are in `Schedule::load` order.
    #[inline(always)]
    pub(super) fn run(&self, data: &mut [Complex<T>]) {
        let (dc, rest) = data.split_first_mut().unwrap();
        let first = *dc;
        (self.inner)(rest);
        *dc = first + rest[0];
        self.product.run::<true>(rest);
        // Position zero always holds bin zero, which reaches every output.
        rest[0] = rest[0] + first;
        (self.inner)(rest);
        self.finish.run::<false>(rest);
    }
}
