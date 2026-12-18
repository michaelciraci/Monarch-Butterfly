//! Experimental row arithmetic. Keep the four complex lanes visible to LLVM
//! without architecture-specific types, pointer casts or explicit SIMD.
use super::{mixed::unrolled, Complex, FftScalar, Row};

#[cfg(feature = "simd-audit-split-arithmetic")]
mod arithmetic;
#[cfg(feature = "simd-audit-native-split")]
use super::SimdBackend;

impl<T: FftScalar> Row<T> {
    #[inline(always)]
    pub(super) fn add(self, rhs: Self) -> Self {
        Self(unrolled(|i| self.0[i] + rhs.0[i]))
    }

    #[inline(always)]
    pub(super) fn sub(self, rhs: Self) -> Self {
        Self(unrolled(|i| self.0[i] - rhs.0[i]))
    }

    #[inline(always)]
    pub(super) fn turn<const INVERSE: bool>(self) -> Self {
        Self(unrolled(|i| {
            let x = self.0[i];
            if INVERSE {
                Complex::new(-x.im, x.re)
            } else {
                Complex::new(x.im, -x.re)
            }
        }))
    }

    #[inline(always)]
    pub(super) fn transpose(rows: [[Complex<T>; 4]; 4]) -> [Self; 4] {
        unrolled(|i| Self(unrolled(|j| rows[j][i])))
    }

    #[inline(always)]
    pub(super) fn scaled(self, factor: T) -> Self {
        Self(unrolled(|i| self.0[i] * factor))
    }

    #[inline(always)]
    pub(super) fn mul_add(self, factor: T, acc: Self) -> Self {
        Self(unrolled(|i| {
            let (x, y) = (self.0[i], acc.0[i]);
            Complex::new(x.re.mul_add(factor, y.re), x.im.mul_add(factor, y.im))
        }))
    }

    #[inline(always)]
    pub(super) fn mul_roots(self, roots: [Complex<T>; 4]) -> Self {
        Self(unrolled(|i| {
            let (x, w) = (self.0[i], roots[i]);
            Complex::new(
                x.re.mul_add(w.re, x.im * -w.im),
                x.im.mul_add(w.re, x.re * w.im),
            )
        }))
    }
}

#[cfg(feature = "simd-audit-portable-loop")]
impl<T: FftScalar> super::ButterflyValue for Complex<T> {
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        self + rhs
    }
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        self - rhs
    }
    #[inline(always)]
    fn turn<const INVERSE: bool>(self) -> Self {
        crate::rotate_odd::<INVERSE, _>(self)
    }
    #[inline(always)]
    fn scale(self) -> Self {
        self * T::FRAC_1_SQRT_2()
    }
}

#[cfg(feature = "simd-audit-portable-loop")]
#[inline(always)]
pub(super) fn square<
    T: super::FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const SIDE: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
    butterfly: impl Fn([Complex<T>; SIDE]) -> [Complex<T>; SIDE],
) {
    use core::array::from_fn;
    assert_eq!(N, SIDE * SIDE);
    type Matrix<T, const D: usize> = [[Complex<T>; D]; D];

    // Keep the columns independent. Only expand the rows within a butterfly.
    #[inline(always)]
    fn pass<T: FftScalar, const D: usize>(
        rows: &Matrix<T, D>,
        out: &mut Matrix<T, D>,
        butterfly: &impl Fn([Complex<T>; D]) -> [Complex<T>; D],
    ) {
        for col in 0..D {
            let y = butterfly(unrolled(|i| rows[i][col]));
            for i in 0..D {
                out[i][col] = y[i];
            }
        }
    }

    let input = input.as_chunks::<SIDE>().0.first_chunk::<SIDE>().unwrap();
    let output = output
        .as_chunks_mut::<SIDE>()
        .0
        .first_chunk_mut::<SIDE>()
        .unwrap();
    // Store both components in row order so the inner loop can load
    // adjacent coefficients even when successive root indices stride by k.
    let twiddle = |k: usize, i: usize| {
        if cfg!(feature = "simd-audit-twiddle-rows") {
            let (re, im) = &const {
                let mut re = [[T::ROOT_RE[0]; SIDE]; SIDE];
                let mut im = [[T::ROOT_IM[0]; SIDE]; SIDE];
                let mut row = 0;
                while row < SIDE {
                    let mut col = 0;
                    while col < SIDE {
                        re[row][col] = T::ROOT_RE[(row * col) % N];
                        im[row][col] = T::ROOT_IM[(row * col) % N];
                        col += 1;
                    }
                    row += 1;
                }
                (re, im)
            };
            Complex::new(re[k][i], if INVERSE { im[k][i] } else { -im[k][i] })
        } else {
            super::scalar_twiddle::<N, INVERSE, T>(i * k)
        }
    };
    #[cfg(feature = "simd-audit-native-split")]
    if matches!(T::Simd::LANES, 2 | 4 | 8) {
        return super::native::overlap::square::<_, N, INVERSE, SIDE>(input, output, twiddle);
    }
    if cfg!(feature = "simd-audit-split") {
        #[cfg(feature = "simd-audit-split-arithmetic")]
        return arithmetic::square::<_, N, INVERSE, SIDE>(input, output, twiddle);
        #[cfg(not(feature = "simd-audit-split-arithmetic"))]
        return split_square::<_, SIDE>(input, output, butterfly, twiddle);
    }
    pass(input, output, &butterfly);
    // Avoid software FMA calls in standalone no_std builds.
    if cfg!(feature = "simd-audit-tiled") {
        for (k, row) in output.iter_mut().enumerate().skip(1) {
            for (i, x) in row.iter_mut().enumerate() {
                *x = *x * twiddle(k, i);
            }
        }
        let mut mid = [[output[0][0]; SIDE]; SIDE];
        const TILE: usize = 4;
        let end = SIDE / TILE * TILE;
        for (i, dst) in mid.as_chunks_mut::<TILE>().0.iter_mut().enumerate() {
            for (k, src) in output.as_chunks::<TILE>().0.iter().enumerate() {
                let tile: [_; TILE] = unrolled(|r| src[r].as_chunks::<TILE>().0[i]);
                for (c, row) in dst.iter_mut().enumerate() {
                    row.as_chunks_mut::<TILE>().0[k] = unrolled(|r| tile[r][c]);
                }
            }
        }
        // Finish the right and bottom edges without visiting the corner twice.
        for i in 0..SIDE {
            for k in (if i < end { end } else { 0 })..SIDE {
                mid[i][k] = output[k][i];
            }
        }
        pass(&mid, output, &butterfly);
    } else {
        let mid = from_fn(|i| {
            from_fn(|k| {
                let x = output[k][i];
                if k == 0 {
                    x
                } else {
                    x * twiddle(k, i)
                }
            })
        });
        pass(&mid, output, &butterfly);
    }
}

#[cfg(feature = "simd-audit-portable-loop")]
#[derive(Clone, Copy)]
pub(super) struct Block<T, const W: usize> {
    pub(super) re: [T; W],
    pub(super) im: [T; W],
}

// Keep one loop over independent lanes. Inline the same scalar butterfly
// into each pass and let LLVM choose the machine vector width.
#[cfg(all(
    feature = "simd-audit-portable-loop",
    not(feature = "simd-audit-split-arithmetic")
))]
#[inline(always)]
fn split_square<T: FftScalar, const D: usize>(
    input: &[[Complex<T>; D]; D],
    output: &mut [[Complex<T>; D]; D],
    butterfly: impl Fn([Complex<T>; D]) -> [Complex<T>; D],
    twiddle: impl Fn(usize, usize) -> Complex<T>,
) {
    #[inline(always)]
    fn lanes<const D: usize>(mut f: impl FnMut(usize)) {
        let width = if cfg!(feature = "simd-audit-split-4") {
            4
        } else {
            D
        };
        let end = D / width * width;
        for group in 0..D / width {
            for lane in 0..width {
                f(group * width + lane);
            }
        }
        for lane in end..D {
            f(lane);
        }
    }

    // Apply twiddles while writing the first pass in transposed order.
    // The next pass reads contiguous lanes from both components of each row.
    let mut rows = [Block {
        re: [T::zero(); D],
        im: [T::zero(); D],
    }; D];
    lanes::<D>(|col| {
        let bins = butterfly(unrolled(|r| input[r][col]));
        for r in 0..D {
            let x = if r == 0 {
                bins[r]
            } else {
                bins[r] * twiddle(r, col)
            };
            rows[col].re[r] = x.re;
            rows[col].im[r] = x.im;
        }
    });
    lanes::<D>(|col| {
        let bins = butterfly(unrolled(|i| Complex::new(rows[i].re[col], rows[i].im[col])));
        for r in 0..D {
            output[r][col] = bins[r];
        }
    });
}
