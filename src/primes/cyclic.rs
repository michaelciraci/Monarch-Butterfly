//! Direct prime transforms with two short coefficient tables.
//!
//! Samples and bins are in the order of powers of a generator g. Then sample i
//! meets bin k at root g^(i + k), which one table of N - 1 roots holds.
use super::{Column, Rader};
use crate::factors::Below;
use crate::simd::MAX_LANES;
use crate::tuning::PRIME_GROUPS as BLOCK;
use crate::{Complex, FftRoots, FftScalar, MAX_TUNED_LEN, Vector};
use core::mem::MaybeUninit;

/// Cosines and sines at g^i, repeated to fill the last vector. Page aligned,
/// because crossing a page made some builds up to 40% slower. Elsewhere the
/// padding would only waste flash.
#[cfg_attr(
    any(target_arch = "x86_64", target_arch = "aarch64"),
    repr(align(4096))
)]
pub struct CyclicRoots<T>([[T; MAX_TUNED_LEN + MAX_LANES]; 2]);

impl<T: FftScalar> CyclicRoots<T> {
    pub(crate) const fn new<const N: usize>() -> Self {
        let mut table = [[<T as FftRoots<N>>::VALUES[0].re; MAX_TUNED_LEN + MAX_LANES]; 2];
        let mut i = 0;
        while i < N - 1 + MAX_LANES {
            let k = Rader::<N, false>::POWERS[i % (N - 1)].get();
            let root = <T as FftRoots<N>>::VALUES[k];
            [table[0][i], table[1][i]] = [root.re, root.im];
            i += 1;
        }
        Self(table)
    }
}

/// Bins g^k and -g^k, with real and imaginary parts apart.
struct Bins<T, const N: usize> {
    low: [[MaybeUninit<T>; N]; 2],
    high: [[MaybeUninit<T>; N]; 2],
}

#[inline(always)]
pub(crate) fn transform<
    T: FftScalar,
    const N: usize,
    const INVERSE: bool,
    const LEN: usize,
    const HALF: usize,
>(
    input: Column<'_, T, N, LEN>,
    output: &mut [Complex<T>; N],
) {
    const { assert!(N == 2 * HALF + 1) }
    let roots = T::cyclic_roots::<N>();
    // Powers half a cycle apart are negatives modulo N. Combine each
    // pair as we load it, using the output as temporary storage.
    let powers = &Rader::<N, false>::POWERS;
    let (low, high) = powers[..N - 1].split_at(HALF);
    let (sums, rest) = output.split_first_chunk_mut::<HALF>().unwrap();
    let diffs = rest.first_chunk_mut::<HALF>().unwrap();
    let first = *input.get(const { Below::new(0) });
    let mut dc = first;
    for i in 0..HALF {
        let a = *input.get(low[i]);
        let b = *input.get(high[i]);
        sums[i] = a + b;
        diffs[i] = a - b;
        dc = dc + sums[i];
    }

    let mut bins = Bins {
        low: [[MaybeUninit::uninit(); N]; 2],
        high: [[MaybeUninit::uninit(); N]; 2],
    };
    // Spread the vectors evenly, since a block of one is slow.
    let vectors = HALF.div_ceil(T::Simd::LANES);
    let blocks = vectors.div_ceil(BLOCK);
    let mut k = 0;
    for b in 0..blocks {
        let width = vectors / blocks + usize::from(b < vectors % blocks);
        let run = match width {
            1 => block::<T, N, HALF, 1>,
            2 => block::<T, N, HALF, 2>,
            3 => block::<T, N, HALF, 3>,
            _ => block::<T, N, HALF, BLOCK>,
        };
        run(k, first, sums, diffs, roots, &mut bins);
        k += width * T::Simd::LANES;
    }

    // The inverse exchanges bins k and -k.
    let (low, high) = if INVERSE { (high, low) } else { (low, high) };
    output[0] = dc;
    let mut scatter = |[re, im]: &[[MaybeUninit<T>; N]; 2], order: &[Below<N>]| {
        for (&at, (&re, &im)) in order.iter().zip(re.iter().zip(im)) {
            // SAFETY: The blocks wrote ceil(half / lanes) vectors into each
            // array. Each order reads only the first half entries.
            output[at.get()] = unsafe { Complex::new(re.assume_init(), im.assume_init()) };
        }
    };
    scatter(&bins.low, low);
    scatter(&bins.high, high);
}

// B vectors of bins, starting at bin k.
#[inline(always)]
fn block<T: FftScalar, const N: usize, const HALF: usize, const B: usize>(
    k: usize,
    first: Complex<T>,
    sums: &[Complex<T>; HALF],
    diffs: &[Complex<T>; HALF],
    roots: &CyclicRoots<T>,
    bins: &mut Bins<T, N>,
) {
    const {
        assert!(T::Simd::LANES <= MAX_LANES);
        assert!(T::Simd::LANES <= HALF);
    }
    let lanes = T::Simd::LANES;
    assert!(k + (B - 1) * lanes < HALF);
    // Slice once so LLVM can elide bounds checks in the loop.
    let span = HALF - 1 + B * lanes;
    let [cosines, sines] = roots.0.each_ref().map(|row| &row[k..k + span]);
    let zero = T::Simd::splat(T::zero());
    let mut even_re = [T::Simd::splat(first.re); B];
    let mut even_im = [T::Simd::splat(first.im); B];
    let mut odd_re = [zero; B];
    let mut odd_im = [zero; B];
    for (i, (sum, diff)) in sums.iter().zip(diffs).enumerate() {
        let (sr, si) = (T::Simd::splat(sum.re), T::Simd::splat(sum.im));
        let (dr, di) = (T::Simd::splat(diff.re), T::Simd::splat(diff.im));
        for b in 0..B {
            let at = i + b * lanes;
            let cos = T::Simd::load(&cosines[at..at + lanes]);
            let sin = T::Simd::load(&sines[at..at + lanes]);
            even_re[b] = T::Simd::mul_add(sr, cos, even_re[b]);
            even_im[b] = T::Simd::mul_add(si, cos, even_im[b]);
            odd_re[b] = T::Simd::mul_add(dr, sin, odd_re[b]);
            odd_im[b] = T::Simd::mul_add(di, sin, odd_im[b]);
        }
    }
    for b in 0..B {
        let at = k + b * lanes;
        T::Simd::store_uninit(&mut bins.low[0][at..], even_re[b] + odd_im[b]);
        T::Simd::store_uninit(&mut bins.low[1][at..], even_im[b] - odd_re[b]);
        T::Simd::store_uninit(&mut bins.high[0][at..], even_re[b] - odd_im[b]);
        T::Simd::store_uninit(&mut bins.high[1][at..], even_im[b] + odd_re[b]);
    }
}
