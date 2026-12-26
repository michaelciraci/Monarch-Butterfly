//! Direct prime transforms whose coefficients fit in two short tables.
//!
//! Let g generate the nonzero residues modulo N, and H = (N - 1) / 2. Then
//! g^(i + H) = -g^i, so i in 0..H picks one sample from every symmetric pair.
//! Taking bins in the same order, pair i meets bin k at root g^(i + k). One
//! table of N - 1 roots, read at i + k, replaces an H x H matrix that would
//! outgrow the L1 cache.
use super::Rader;
use crate::simd::{gather, scatter};
use crate::{Complex, FftRoots, FftScalar, MAX_LEN, MAX_SIMD_LANES, SimdBackend};
use core::mem::MaybeUninit;

/// Cosines and sines at g^i, repeated far enough to fill the last vector.
/// Aligned to stay within one page. Every bin slides over the table, and a
/// page boundary inside it made some builds up to 40% slower.
#[repr(align(4096))]
pub struct CyclicRoots<T>([[T; MAX_LEN + MAX_SIMD_LANES]; 2]);

pub(crate) const fn roots<T: FftScalar, const N: usize>() -> CyclicRoots<T> {
    let mut table = [[<T as FftRoots<N>>::VALUES[0].re; MAX_LEN + MAX_SIMD_LANES]; 2];
    let mut i = 0;
    while i < N - 1 + MAX_SIMD_LANES {
        let k = Rader::<N, false>::POWERS[i % (N - 1)].get();
        let root = <T as FftRoots<N>>::VALUES[k];
        [table[0][i], table[1][i]] = [root.re, root.im];
        i += 1;
    }
    CyclicRoots(table)
}

// Four accumulators per vector of bins. Leave registers for the samples and
// coefficients.
const BLOCK: usize = if cfg!(target_arch = "aarch64") { 4 } else { 3 };

/// Bins g^k and -g^k, with real and imaginary parts apart.
struct Bins<T, const N: usize> {
    low: [[T; N]; 2],
    high: [[T; N]; 2],
}

// B vectors of bins, starting at bin k.
#[inline(always)]
fn block<T: FftScalar, const N: usize, const B: usize>(
    k: usize,
    first: Complex<T>,
    sums: &[Complex<T>],
    diffs: &[Complex<T>],
    roots: &CyclicRoots<T>,
    bins: &mut Bins<T, N>,
) {
    let lanes = T::Simd::LANES;
    let half = N / 2;
    assert!(lanes <= half && k + (B - 1) * lanes < half);
    assert!(sums.len() == half && diffs.len() == half);
    let zero = T::Simd::splat(T::zero());
    let mut even_re = [T::Simd::splat(first.re); B];
    let mut even_im = [T::Simd::splat(first.im); B];
    let mut odd_re = [zero; B];
    let mut odd_im = [zero; B];
    for (i, (sum, diff)) in sums.iter().zip(diffs).enumerate() {
        let (sr, si) = (T::Simd::splat(sum.re), T::Simd::splat(sum.im));
        let (dr, di) = (T::Simd::splat(diff.re), T::Simd::splat(diff.im));
        for b in 0..B {
            let at = i + k + b * lanes;
            // SAFETY: at + lanes < 2 * half + lanes, which the padded table
            // covers.
            let (cos, sin) = unsafe {
                (
                    T::Simd::load(roots.0[0].as_ptr().add(at)),
                    T::Simd::load(roots.0[1].as_ptr().add(at)),
                )
            };
            even_re[b] = T::Simd::mul_add(sr, cos, even_re[b]);
            even_im[b] = T::Simd::mul_add(si, cos, even_im[b]);
            odd_re[b] = T::Simd::mul_add(dr, sin, odd_re[b]);
            odd_im[b] = T::Simd::mul_add(di, sin, odd_im[b]);
        }
    }
    for b in 0..B {
        let at = k + b * lanes;
        // SAFETY: at < half and lanes <= half, so each store ends before N.
        unsafe {
            let store = |out: &mut [T; N], v| T::Simd::store(out.as_mut_ptr().add(at), v);
            store(&mut bins.low[0], even_re[b] + odd_im[b]);
            store(&mut bins.low[1], even_im[b] - odd_re[b]);
            store(&mut bins.high[0], even_re[b] - odd_im[b]);
            store(&mut bins.high[1], even_im[b] + odd_re[b]);
        }
    }
}

#[inline(always)]
pub(crate) fn run<T: FftScalar, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    transform::<T, N, INVERSE>(input, output, T::cyclic_roots::<N>());
}

fn transform<T: FftScalar, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
    roots: &CyclicRoots<T>,
) {
    let half = N / 2;
    let powers = &Rader::<N, false>::POWERS;
    // The output holds the samples until the bins are done.
    let samples = &mut output[..N - 1];
    // SAFETY: `gather` only writes initialized samples.
    gather(input, &powers[..N - 1], unsafe {
        &mut *(&raw mut *samples as *mut [MaybeUninit<Complex<T>>])
    });
    let (a, b) = samples.split_at_mut(half);
    let mut dc = input[0];
    for (a, b) in a.iter_mut().zip(b) {
        (*a, *b) = (*a + *b, *a - *b);
        dc = dc + *a;
    }
    let (sums, diffs) = samples.split_at(half);

    let mut bins = Bins {
        low: [[T::zero(); N]; 2],
        high: [[T::zero(); N]; 2],
    };
    // Spread the vectors evenly. A block of one would wait on its own sums.
    let vectors = half.div_ceil(T::Simd::LANES);
    let blocks = vectors.div_ceil(BLOCK);
    let mut k = 0;
    for b in 0..blocks {
        let width = vectors / blocks + usize::from(b < vectors % blocks);
        let run = match width {
            1 => block::<T, N, 1>,
            2 => block::<T, N, 2>,
            3 => block::<T, N, 3>,
            _ => block::<T, N, BLOCK>,
        };
        run(k, input[0], sums, diffs, roots, &mut bins);
        k += width * T::Simd::LANES;
    }

    // The inverse exchanges bins k and -k.
    let (low, high) = powers[..N - 1].split_at(half);
    let (low, high) = if INVERSE { (high, low) } else { (low, high) };
    output[0] = dc;
    scatter(&bins.low, low, output);
    scatter(&bins.high, high, output);
}
