//! Rader's algorithm for primes above `MAX_TUNED_LEN`, inside the output buffer.
//!
//! Both transforms of length M = P - 1 are the same forward FFT, run in place. The
//! permutations follow their cycles, so nothing needs more storage.
//!
//! Arrays have the length N of the whole transform, because stable Rust cannot name
//! P - 1 as a const argument.
use super::spectrum::spectrum;
use crate::factors::generator;
use crate::roots::{fill_roots, from_f64_all};
use crate::{Complex, FftScalar};

/// The powers of a generator of the prime p, for the first p - 1 positions. Then the
/// transformed kernel of a convolution of length m, which is normalized.
pub(super) const fn rader<const N: usize>(
    p: usize,
    m: usize,
    inverse: bool,
) -> ([u32; N], [Complex<f64>; N]) {
    assert!(m == p - 1 || m >= 2 * p - 3);
    let g = generator(p);
    let mut powers = [0; N];
    let mut kernel = [Complex::ZERO; N];
    let mut roots = [Complex::ZERO; N];
    fill_roots(&mut roots, p);
    let (mut i, mut value) = (0, 1);
    while i < p - 1 {
        powers[i] = value as u32;
        let w = roots[value];
        let im = if inverse { w.im } else { -w.im };
        let w = Complex {
            re: w.re / m as f64,
            im: im / m as f64,
        };
        // In reverse order. A longer kernel also wraps around the end.
        kernel[(p - 1 - i) % (p - 1)] = w;
        kernel[(m - i) % m] = w;
        value = value * g % p;
        i += 1;
    }
    (powers, spectrum(kernel, m))
}

/// Everything but the inner FFT.
pub struct Convolution<T: 'static, const N: usize> {
    /// The input sample that each position starts with.
    pub(super) load: [u32; N],
    product: Cycles<N>,
    factors: [Complex<T>; N],
    finish: Cycles<N>,
}

impl<T: FftScalar, const N: usize> Convolution<T, N> {
    /// `order` gives the sample that the inner FFT expects at each position.
    pub(super) const fn new(p: usize, order: &[u32; N], inverse: bool) -> Self {
        let m = p - 1;
        let (powers, factors) = rader(p, m, inverse);
        let mut load = [0; N];
        let mut finish = [0; N];
        let mut i = 0;
        while i < m {
            let sample = powers[order[i] as usize];
            assert!((sample as usize) < p);
            load[i + 1] = sample;
            // The second transform is forward too, which reverses its results.
            finish[powers[i] as usize - 1] = i as u32;
            i += 1;
        }
        Self {
            load,
            product: Cycles::new(order, m),
            factors: from_f64_all(&factors),
            finish: Cycles::new(&finish, m),
        }
    }

    /// Transform P samples that are in `load` order. `inner` is the forward
    /// FFT of length P - 1, in place on samples in block order.
    #[inline(always)]
    pub(super) fn run(&self, data: &mut [Complex<T>], inner: fn(&mut [Complex<T>])) {
        let (dc, rest) = data.split_first_mut().unwrap();
        let first = *dc;
        inner(rest);
        *dc = first + rest[0];
        for (x, &w) in rest.iter_mut().zip(&self.factors) {
            *x = multiply(*x, w);
        }
        self.product.permute(rest);
        // This reaches every output.
        rest[0] = rest[0] + first;
        inner(rest);
        self.finish.permute(rest);
    }
}

#[inline(always)]
pub(super) fn multiply<T: FftScalar>(x: Complex<T>, w: Complex<T>) -> Complex<T> {
    Complex::new(
        x.re.algebraic_mul(w.re)
            .algebraic_sub(x.im.algebraic_mul(w.im)),
        x.re.algebraic_mul(w.im)
            .algebraic_add(x.im.algebraic_mul(w.re)),
    )
}

/// A permutation, as the positions of each cycle in turn.
struct Cycles<const N: usize>([u32; N]);

impl<const N: usize> Cycles<N> {
    /// Marks the last position of each cycle.
    const END: u32 = 1 << 31;

    /// The permutation `to[i] = from[source[i]]` of `len` samples.
    const fn new(source: &[u32; N], len: usize) -> Self {
        let mut out = [0; N];
        let mut seen = [false; N];
        let (mut count, mut start) = (0, 0);
        while start < len {
            if !seen[start] {
                let mut i = start;
                while !seen[i] {
                    assert!(i < len);
                    seen[i] = true;
                    out[count] = i as u32;
                    count += 1;
                    i = source[i] as usize;
                }
                out[count - 1] |= Self::END;
            }
            start += 1;
        }
        Self(out)
    }

    #[inline(always)]
    fn permute<T: FftScalar>(&self, data: &mut [Complex<T>]) {
        // `new` checks the positions. The minimum shows LLVM that they fit.
        let last = data.len() - 1;
        let position = |entry: u32| ((entry & !Self::END) as usize).min(last);
        let mut entries = self.0[..data.len()].iter();
        while let Some(&entry) = entries.next() {
            let mut hole = position(entry);
            let first = data[hole];
            if entry & Self::END == 0 {
                for &entry in entries.by_ref() {
                    let next = position(entry);
                    data[hole] = data[next];
                    hole = next;
                    if entry & Self::END != 0 {
                        break;
                    }
                }
            }
            data[hole] = first;
        }
    }
}
