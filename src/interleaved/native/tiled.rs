//! Two passes over a square. One vector holds W independent columns.
//! Transpose complete W×W tiles between passes, including the right and
//! bottom edges. Overlap is safe because repeated columns are identical
//! and each pass reads a different buffer from the one it writes.
use super::{butterfly, Complex, FftRoots, FftScalar, Pack, SimdBackend, Vector};
use core::array::from_fn;

#[cfg(target_arch = "aarch64")]
mod neon;
#[cfg(target_arch = "x86_64")]
mod x86;

pub(crate) trait Tile<const W: usize>: FftScalar {
    fn split(x: &[Complex<Self>; W]) -> (Vector<Self>, Vector<Self>);
    fn join(re: Vector<Self>, im: Vector<Self>, out: &mut [Complex<Self>; W]);
    fn transpose(rows: [Vector<Self>; W]) -> [Vector<Self>; W];
}

// Small radix-2 kernels already fit interleaved. When a vector holds
// only one complex number, prefer the existing single-column schedule
// once the two components of the input alone occupy more than 16 registers.
const fn prefer_split(d: usize, w: usize) -> bool {
    d > 4 && (w > 2 || (!d.is_power_of_two() && 2 * d <= 16))
}

#[inline(always)]
fn start<const D: usize, const W: usize>(g: usize) -> usize {
    (g * W).min(D.saturating_sub(W))
}

#[inline(always)]
pub(crate) fn square<
    T: FftRoots<N> + Tile<W>,
    const N: usize,
    const INVERSE: bool,
    const D: usize,
    const W: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) -> bool {
    if const { D < W || (!cfg!(feature = "simd-audit-tiles") && !prefer_split(D, W)) } {
        return false;
    }
    assert_eq!(T::Simd::LANES, W);
    assert_eq!(D * D, N);
    let mut re = [[T::zero(); D]; D];
    let mut im = [[T::zero(); D]; D];
    let (wr, wi) = &const {
        let mut re = [[T::ROOT_RE[0]; D]; D];
        let mut im = [[T::ROOT_IM[0]; D]; D];
        let mut r = 0;
        while r < D {
            let mut c = 0;
            while c < D {
                re[r][c] = T::ROOT_RE[(r * c) % N];
                im[r][c] = T::ROOT_IM[(r * c) % N];
                c += 1;
            }
            r += 1;
        }
        (re, im)
    };
    let load = |row: &[T; D], c: usize| {
        let lanes = row[c..].first_chunk::<W>().unwrap();
        // SAFETY: W equals the backend width and the whole chunk is initialized.
        unsafe { T::Simd::load(lanes.as_ptr()) }
    };
    for g in 0..D.div_ceil(W) {
        let c = start::<D, W>(g);
        let bins = butterfly::<Pack<T>, N, INVERSE, D, _>(|r| {
            let (re, im) = T::split(input[r * D + c..].first_chunk().unwrap());
            Pack { re, im }
        });
        for h in 0..D.div_ceil(W) {
            let r = start::<D, W>(h);
            // Finish one tile before starting the next. Only its W products
            // must be available together for the register transpose.
            let tile: [_; W] = from_fn(|i| {
                let k = r + i;
                let x = bins[k];
                if k == 0 {
                    return x;
                }
                let a = load(&wr[k], c);
                let b = load(&wi[k], c);
                let neg_b = T::Simd::sub(T::Simd::splat(-T::zero()), b);
                let (minus_sin, sin) = if INVERSE { (neg_b, b) } else { (b, neg_b) };
                Pack::<T> {
                    re: T::Simd::mul_add(x.re, a, T::Simd::mul(x.im, minus_sin)),
                    im: T::Simd::mul_add(x.im, a, T::Simd::mul(x.re, sin)),
                }
            });
            let real = T::transpose(tile.map(|x| x.re));
            let imag = T::transpose(tile.map(|x| x.im));
            for j in 0..W {
                let dst_re = re[c + j][r..].first_chunk_mut::<W>().unwrap();
                let dst_im = im[c + j][r..].first_chunk_mut::<W>().unwrap();
                // SAFETY: Each destination is a complete writable vector.
                unsafe {
                    T::Simd::store(dst_re.as_mut_ptr(), real[j]);
                    T::Simd::store(dst_im.as_mut_ptr(), imag[j]);
                }
            }
        }
    }
    for g in 0..D.div_ceil(W) {
        let c = start::<D, W>(g);
        let bins = butterfly::<Pack<T>, N, INVERSE, D, _>(|r| Pack {
            re: load(&re[r], c),
            im: load(&im[r], c),
        });
        for (r, x) in bins.into_iter().enumerate() {
            T::join(x.re, x.im, output[r * D + c..].first_chunk_mut().unwrap());
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn native_lane_order() {
        fn check<T: Tile<W> + core::fmt::Debug, const W: usize>() {
            assert_eq!(W, T::Simd::LANES);
            let value = |r: usize, c: usize| {
                let n = T::from_f64((1 + r * W + c) as f64);
                Complex::new(n, -n)
            };
            let rows: [_; W] = from_fn(|r| T::split(&from_fn(|c| value(r, c))));
            let re = T::transpose(rows.map(|x| x.0));
            let im = T::transpose(rows.map(|x| x.1));
            for c in 0..W {
                let mut out = [Complex::new(T::zero(), T::zero()); W];
                T::join(re[c], im[c], &mut out);
                assert_eq!(out, from_fn(|r| value(r, c)));
            }
        }
        check::<f32, { <f32 as FftScalar>::Simd::LANES }>();
        check::<f64, { <f64 as FftScalar>::Simd::LANES }>();
    }

    #[test]
    fn overlap_covers_each_column_without_crossing_row_boundaries() {
        fn check<const D: usize, const W: usize>() {
            let mut seen = [false; D];
            for i in 0..D.div_ceil(W) {
                let c = start::<D, W>(i);
                seen[c..c + W].fill(true);
            }
            assert!(seen.into_iter().all(|x| x));
        }
        check::<5, 2>();
        check::<7, 4>();
        check::<8, 8>();
        check::<13, 8>();
    }
}
