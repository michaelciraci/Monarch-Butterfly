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
use super::{Complex, FftScalar};
use crate::factors::smallest_factor;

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

const fn power(base: usize, mut exponent: usize, modulus: usize) -> usize {
    let (mut result, mut base) = (1, base as u64);
    let m = modulus as u64;
    while exponent > 0 {
        if exponent % 2 == 1 {
            result = result * base % m;
        }
        base = base * base % m;
        exponent /= 2;
    }
    result as usize
}

// A generator of the nonzero residues has no smaller order dividing P - 1.
const fn generator(p: usize) -> usize {
    let mut g = 2;
    'next: loop {
        let mut rest = p - 1;
        while rest > 1 {
            let f = smallest_factor(rest);
            if power(g, (p - 1) / f, p) == 1 {
                g += 1;
                continue 'next;
            }
            rest /= f;
        }
        return g;
    }
}

pub(super) const fn root(k: usize, n: usize) -> Complex<f64> {
    let angle = core::f64::consts::TAU * k as f64 / n as f64;
    Complex::new(trig_const::cos(angle), trig_const::sin(angle))
}

const fn product(a: Complex<f64>, b: Complex<f64>) -> Complex<f64> {
    Complex::new(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re)
}

// Four rows hold the power of two above 2N.
type Padded<const N: usize> = [[Complex<f64>; N]; 4];

/// Forward radix-2 transform of the first `len` samples, a power of two.
const fn radix2<const N: usize>(x: &mut Padded<N>, len: usize) {
    let bits = len.trailing_zeros();
    let mut i = 0;
    while i < len {
        let j = i.reverse_bits() >> (usize::BITS - bits);
        if i < j {
            let v = x[i / N][i % N];
            x[i / N][i % N] = x[j / N][j % N];
            x[j / N][j % N] = v;
        }
        i += 1;
    }
    let mut half = 1;
    while half < len {
        let mut k = 0;
        while k < half {
            let w = root(2 * half - k, 2 * half);
            let mut i = k;
            while i < len {
                let j = i + half;
                let (a, b) = (x[i / N][i % N], product(x[j / N][j % N], w));
                x[i / N][i % N] = Complex::new(a.re + b.re, a.im + b.im);
                x[j / N][j % N] = Complex::new(a.re - b.re, a.im - b.im);
                i += 2 * half;
            }
            k += 1;
        }
        half *= 2;
    }
}

/// Forward transform of the first `len` samples with Bluestein's algorithm,
/// which takes the compiler about as long for any length.
const fn spectrum<const N: usize>(mut x: [Complex<f64>; N], len: usize) -> [Complex<f64>; N] {
    let size = (2 * len).next_power_of_two();
    let zero = Complex::new(0.0, 0.0);
    let mut chirp = [zero; N];
    let mut a = [[zero; N]; 4];
    let mut b = [[zero; N]; 4];
    let mut i = 0;
    while i < len {
        let w = root(i * i % (2 * len), 2 * len);
        chirp[i] = Complex::new(w.re, -w.im);
        // Conjugated input and output turn the last transform into an inverse.
        a[i / N][i % N] = product(x[i], chirp[i]);
        b[i / N][i % N] = w;
        if i > 0 {
            let j = size - i;
            b[j / N][j % N] = w;
        }
        i += 1;
    }
    radix2(&mut a, size);
    radix2(&mut b, size);
    let mut i = 0;
    while i < size {
        let v = product(a[i / N][i % N], b[i / N][i % N]);
        a[i / N][i % N] = Complex::new(v.re, -v.im);
        i += 1;
    }
    radix2(&mut a, size);
    let mut i = 0;
    while i < len {
        let v = Complex::new(a[0][i].re / size as f64, -a[0][i].im / size as f64);
        x[i] = product(v, chirp[i]);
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
            factors: [Complex::new(0.0, 0.0); N],
            finish: [0; N],
        };
    }
    let m = p - 1;
    let g = generator(p);
    let mut powers = [0; N];
    let mut kernel = [Complex::new(0.0, 0.0); N];
    let (mut i, mut value) = (0, 1);
    while i < m {
        powers[i] = value;
        // The kernel at -i is the root at g^i. Samples are roots over M, which
        // normalizes the inverse inner transform.
        let w = root(value, p);
        let im = if inverse { w.im } else { -w.im };
        kernel[(m - i) % m] = Complex::new(w.re / m as f64, im / m as f64);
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
    let mut factors = [Complex::new(0.0, 0.0); N];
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

pub(super) struct Convolution<T: 'static, const N: usize> {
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
