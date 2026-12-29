//! Rader's algorithm for primes above `MAX_TUNED_LEN`, inside the output buffer.
//!
//! Both transforms of length M = P - 1 are the same forward FFT, run in place. The
//! permutations follow their cycles, so nothing needs more storage. M can have a
//! large prime factor itself, which nests these steps.
//!
//! Arrays have the length N of the whole transform, because stable Rust cannot name
//! P - 1 as a const argument.
use super::spectrum::spectrum;
use crate::factors::generator;
use crate::roots::fill_roots;
use crate::{Complex, FftScalar};

// Marks the last position of each cycle.
const END: u32 = 1 << 31;

/// Everything but the inner FFT, in double precision.
pub(super) struct Schedule<const N: usize> {
    /// The input sample that each position starts with.
    pub(super) load: [u32; N],
    product: [u32; N],
    pub(super) factors: [Complex<f64>; N],
    finish: [u32; N],
}

impl<const N: usize> Schedule<N> {
    /// `order` gives the sample that the inner FFT expects at each position.
    pub(super) const fn new(p: usize, order: &[u32; N], inverse: bool) -> Self {
        if p < 3 {
            // Unused levels of nesting.
            return Self {
                load: [0; N],
                product: [0; N],
                factors: [Complex::ZERO; N],
                finish: [0; N],
            };
        }
        let m = p - 1;
        let g = generator(p);
        let mut powers = [0; N];
        let mut kernel = [Complex::ZERO; N];
        let mut roots = [Complex::ZERO; N];
        fill_roots(&mut roots, p);
        let (mut i, mut value) = (0, 1);
        while i < m {
            powers[i] = value;
            // Dividing by M here normalizes the inverse transform.
            let w = roots[value];
            let im = if inverse { w.im } else { -w.im };
            kernel[(m - i) % m] = Complex {
                re: w.re / m as f64,
                im: im / m as f64,
            };
            value = value * g % p;
            i += 1;
        }
        let mut load = [0; N];
        let mut finish = [0; N];
        let mut i = 0;
        while i < m {
            let sample = powers[order[i] as usize];
            assert!(sample < p);
            load[i + 1] = sample as u32;
            // The second transform is forward too, which reverses its results.
            finish[powers[i] - 1] = i as u32;
            i += 1;
        }
        Self {
            load,
            product: cycles(order, m),
            factors: spectrum(kernel, m),
            finish: cycles(&finish, m),
        }
    }
}

pub struct Convolution<T: 'static, const N: usize> {
    product: [u32; N],
    factors: [Complex<T>; N],
    finish: [u32; N],
}

impl<T: FftScalar, const N: usize> Convolution<T, N> {
    pub(super) const fn new(schedule: &Schedule<N>, factors: [Complex<T>; N]) -> Self {
        Self {
            product: schedule.product,
            factors,
            finish: schedule.finish,
        }
    }

    /// Transform P samples that are in `Schedule::load` order. `inner` is the forward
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
        permute(&self.product[..rest.len()], rest);
        // This reaches every output.
        rest[0] = rest[0] + first;
        inner(rest);
        permute(&self.finish[..rest.len()], rest);
    }
}

#[inline(always)]
fn multiply<T: FftScalar>(x: Complex<T>, w: Complex<T>) -> Complex<T> {
    Complex::new(
        x.re.algebraic_mul(w.re)
            .algebraic_sub(x.im.algebraic_mul(w.im)),
        x.re.algebraic_mul(w.im)
            .algebraic_add(x.im.algebraic_mul(w.re)),
    )
}

/// Save the first sample of each cycle, then fill each hole from the next
/// position. The last hole gets the saved sample.
#[inline(always)]
fn permute<T: FftScalar>(cycles: &[u32], data: &mut [Complex<T>]) {
    // The `cycles` function checks the positions. The minimum shows LLVM that they fit.
    let last = data.len() - 1;
    let position = |entry: u32| ((entry & !END) as usize).min(last);
    let mut entries = cycles.iter();
    while let Some(&entry) = entries.next() {
        let mut hole = position(entry);
        let first = data[hole];
        if entry & END == 0 {
            for &entry in entries.by_ref() {
                let next = position(entry);
                data[hole] = data[next];
                hole = next;
                if entry & END != 0 {
                    break;
                }
            }
        }
        data[hole] = first;
    }
}

/// Positions in the order `permute` visits them, for `to[i] = from[source[i]]`.
const fn cycles<const N: usize>(source: &[u32; N], len: usize) -> [u32; N] {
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
            out[count - 1] |= END;
        }
        start += 1;
    }
    out
}
