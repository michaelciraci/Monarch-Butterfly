//! Rader's algorithm uses a cyclic convolution of length P - 1.
//! A second forward FFT replaces the inverse. We divide the kernel by
//! the FFT length and undo the reversal when writing the output.
use super::spectrum::spectrum;
use crate::factors::generator;
use crate::roots::{fill_roots, from_f64_all};
use crate::{Complex, FftScalar};

pub struct RaderTables<T, const N: usize> {
    /// The first P - 1 entries are successive powers of a generator modulo P.
    pub(super) powers: [u32; N],
    pub(super) spectrum: [Complex<T>; N],
}

impl<T: FftScalar, const N: usize> RaderTables<T, N> {
    pub(crate) const fn new(p: usize, m: usize, inverse: bool) -> Self {
        let len = p - 1;
        assert!(m == len || m >= 2 * len - 1);
        let g = generator(p);
        let mut powers = [0; N];
        let mut kernel = [Complex::ZERO; N];
        let mut roots = [Complex::ZERO; N];
        fill_roots(&mut roots, p);
        let (mut i, mut value) = (0, 1);
        while i < len {
            powers[i] = value as u32;
            let w = roots[value];
            let im = if inverse { w.im } else { -w.im };
            let w = Complex {
                re: w.re / m as f64,
                im: im / m as f64,
            };
            kernel[(len - i) % len] = w;
            // With padding, offset -i wraps to m - i instead of len - i.
            if m > len && i > 0 {
                kernel[m - i] = w;
            }
            value = value * g % p;
            i += 1;
        }
        Self {
            powers,
            spectrum: from_f64_all(&spectrum(kernel, m)),
        }
    }
}

/// In-place Rader. The tables have room for N samples because stable Rust
/// cannot use P - 1 as a generic array length.
pub struct Convolution<T: 'static, const N: usize> {
    /// The input sample that each position starts with.
    pub(super) load: [u32; N],
    product: Cycles<N>,
    spectrum: [Complex<T>; N],
    finish: Cycles<N>,
}

impl<T: FftScalar, const N: usize> Convolution<T, N> {
    /// `order` gives the sample that the inner FFT expects at each position.
    pub(super) const fn new(p: usize, order: &[u32; N], inverse: bool) -> Self {
        let m = p - 1;
        let RaderTables { powers, spectrum } = RaderTables::new(p, m, inverse);
        let mut load = [0; N];
        let mut finish = [0; N];
        let mut i = 0;
        while i < m {
            let sample = powers[order[i] as usize];
            assert!((sample as usize) < p);
            load[i + 1] = sample;
            finish[powers[i] as usize - 1] = i as u32;
            i += 1;
        }
        Self {
            load,
            product: Cycles::new(order, m),
            spectrum,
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
        for (x, &w) in rest.iter_mut().zip(&self.spectrum) {
            *x = multiply(*x, w);
        }
        self.product.permute(rest);
        // Adding the first sample to DC contributes it to every bin.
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
