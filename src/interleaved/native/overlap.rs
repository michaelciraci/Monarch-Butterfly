//! Baseline using scalar lane construction and an unfused twiddle product.
use super::super::portable::Block;
use super::*;
use core::array::from_fn;

impl<T: FftScalar> Pack<T> {
    #[inline(always)]
    fn load<const D: usize, const W: usize>(
        r: usize,
        start: usize,
        source: &impl Fn(usize, usize) -> Complex<T>,
    ) -> Self {
        // Pad only the last group. No butterfly mixes columns.
        let values: [_; W] = from_fn(|i| {
            if start + i < D {
                source(r, start + i)
            } else {
                Complex::new(T::zero(), T::zero())
            }
        });
        assert_eq!(W, T::Simd::LANES);
        // SAFETY: Both arrays contain exactly one initialized vector.
        unsafe {
            Self {
                re: T::Simd::load(values.map(|x| x.re).as_ptr()),
                im: T::Simd::load(values.map(|x| x.im).as_ptr()),
            }
        }
    }

    #[inline(always)]
    fn unpack<const W: usize>(self) -> Block<T, W> {
        assert_eq!(W, T::Simd::LANES);
        let mut block = Block {
            re: [T::zero(); W],
            im: [T::zero(); W],
        };
        // SAFETY: Each component has space for exactly one vector.
        unsafe {
            T::Simd::store(block.re.as_mut_ptr(), self.re);
            T::Simd::store(block.im.as_mut_ptr(), self.im);
        }
        block
    }

    // Match the unfused product between passes in the other split kernels.
    #[inline(always)]
    fn twiddle(self, w: Self) -> Self {
        Self {
            re: T::Simd::sub(T::Simd::mul(self.re, w.re), T::Simd::mul(self.im, w.im)),
            im: T::Simd::add(T::Simd::mul(self.re, w.im), T::Simd::mul(self.im, w.re)),
        }
    }
}

#[inline(always)]
fn pass<T: FftRoots<N>, const N: usize, const INVERSE: bool, const D: usize, const W: usize>(
    read: impl Fn(usize, usize) -> Complex<T>,
    roots: Option<impl Fn(usize, usize) -> Complex<T>>,
    mut write: impl FnMut(usize, usize, Complex<T>),
) {
    for group in 0..D.div_ceil(W) {
        // Shift the final group back. Only sub-vector matrices need padding.
        let start = (group * W).min(D.saturating_sub(W));
        let bins = butterfly::<Pack<T>, N, INVERSE, D, _>(|r| Pack::load::<D, W>(r, start, &read));
        for (r, mut bin) in bins.into_iter().enumerate() {
            if let Some(w) = &roots {
                if r != 0 {
                    bin = bin.twiddle(Pack::load::<D, W>(r, start, w));
                }
            }
            let block = bin.unpack::<W>();
            for i in 0..W.min(D - start) {
                write(r, start + i, Complex::new(block.re[i], block.im[i]));
            }
        }
    }
}

#[inline(always)]
pub(in crate::interleaved) fn square<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const D: usize,
>(
    input: &[[Complex<T>; D]; D],
    output: &mut [[Complex<T>; D]; D],
    twiddle: impl Fn(usize, usize) -> Complex<T>,
) {
    #[inline(always)]
    fn run<T: FftRoots<N>, const N: usize, const INVERSE: bool, const D: usize, const W: usize>(
        input: &[[Complex<T>; D]; D],
        output: &mut [[Complex<T>; D]; D],
        twiddle: impl Fn(usize, usize) -> Complex<T>,
    ) {
        let mut rows = [Block {
            re: [T::zero(); D],
            im: [T::zero(); D],
        }; D];
        pass::<T, N, INVERSE, D, W>(
            |r, c| input[r][c],
            Some(twiddle),
            |r, c, x| {
                rows[c].re[r] = x.re;
                rows[c].im[r] = x.im;
            },
        );
        pass::<T, N, INVERSE, D, W>(
            |r, c| Complex::new(rows[r].re[c], rows[r].im[c]),
            None::<fn(usize, usize) -> Complex<T>>,
            |r, c, x| output[r][c] = x,
        );
    }
    match T::Simd::LANES {
        2 => run::<T, N, INVERSE, D, 2>(input, output, twiddle),
        4 => run::<T, N, INVERSE, D, 4>(input, output, twiddle),
        8 => run::<T, N, INVERSE, D, 8>(input, output, twiddle),
        _ => unreachable!(),
    }
}
