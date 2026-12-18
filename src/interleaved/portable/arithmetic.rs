//! Split each group once at the input and reinterleave at the final store.
use super::super::{
    mixed::{butterfly, MixedValue},
    ButterflyValue, FftRoots,
};
use super::{Block, Complex, FftScalar};
use core::array::from_fn;

impl<T: FftScalar, const W: usize> ButterflyValue for Block<T, W> {
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self {
            re: from_fn(|i| self.re[i] + rhs.re[i]),
            im: from_fn(|i| self.im[i] + rhs.im[i]),
        }
    }

    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self {
            re: from_fn(|i| self.re[i] - rhs.re[i]),
            im: from_fn(|i| self.im[i] - rhs.im[i]),
        }
    }

    #[inline(always)]
    fn turn<const INVERSE: bool>(self) -> Self {
        if INVERSE {
            Self {
                re: self.im.map(|x| -x),
                im: self.re,
            }
        } else {
            Self {
                re: self.im,
                im: self.re.map(|x| -x),
            }
        }
    }

    #[inline(always)]
    fn scale(self) -> Self {
        self.scaled(T::FRAC_1_SQRT_2())
    }
}

impl<T: FftScalar, const W: usize> MixedValue for Block<T, W> {
    type Scalar = T;

    #[inline(always)]
    fn scaled(self, factor: T) -> Self {
        Self {
            re: self.re.map(|x| x * factor),
            im: self.im.map(|x| x * factor),
        }
    }

    #[inline(always)]
    fn mul_add(self, factor: T, acc: Self) -> Self {
        Self {
            re: from_fn(|i| self.re[i].mul_add(factor, acc.re[i])),
            im: from_fn(|i| self.im[i].mul_add(factor, acc.im[i])),
        }
    }

    #[inline(always)]
    fn mul_root(self, root: Complex<T>) -> Self {
        Self {
            re: from_fn(|i| self.re[i].mul_add(root.re, self.im[i] * -root.im)),
            im: from_fn(|i| self.im[i].mul_add(root.re, self.re[i] * root.im)),
        }
    }
}

// Full groups and the tail use the same butterfly with different lane counts.
#[inline(always)]
fn group<T: FftRoots<N>, const N: usize, const INVERSE: bool, const D: usize, const W: usize>(
    start: usize,
    read: &impl Fn(usize, usize) -> (T, T),
    write: &mut impl FnMut(usize, usize, T, T),
) {
    let bins = butterfly::<Block<T, W>, N, INVERSE, D, _>(|r| Block {
        re: from_fn(|i| read(r, start + i).0),
        im: from_fn(|i| read(r, start + i).1),
    });
    for (r, bin) in bins.iter().enumerate() {
        for i in 0..W {
            write(r, start + i, bin.re[i], bin.im[i]);
        }
    }
}

#[inline(always)]
fn pass<T: FftRoots<N>, const N: usize, const INVERSE: bool, const D: usize>(
    read: impl Fn(usize, usize) -> (T, T),
    mut write: impl FnMut(usize, usize, T, T),
) {
    for g in 0..D / 4 {
        group::<T, N, INVERSE, D, 4>(4 * g, &read, &mut write);
    }
    for col in D / 4 * 4..D {
        group::<T, N, INVERSE, D, 1>(col, &read, &mut write);
    }
}

#[inline(always)]
pub(super) fn square<T: FftRoots<N>, const N: usize, const INVERSE: bool, const D: usize>(
    input: &[[Complex<T>; D]; D],
    output: &mut [[Complex<T>; D]; D],
    twiddle: impl Fn(usize, usize) -> Complex<T>,
) {
    let mut rows = [Block {
        re: [T::zero(); D],
        im: [T::zero(); D],
    }; D];
    pass::<T, N, INVERSE, D>(
        |r, c| (input[r][c].re, input[r][c].im),
        |r, c, re, im| {
            // Match Split4's unfused complex product between passes.
            let (re, im) = if r == 0 {
                (re, im)
            } else {
                let w = twiddle(r, c);
                (re * w.re - im * w.im, re * w.im + im * w.re)
            };
            rows[c].re[r] = re;
            rows[c].im[r] = im;
        },
    );
    pass::<T, N, INVERSE, D>(
        |r, c| (rows[r].re[c], rows[r].im[c]),
        |r, c, re, im| output[r][c] = Complex::new(re, im),
    );
}
