//! Specialized 9 × 9 and 3 × power-of-two transforms.
use super::{CooleyBuffer, Split};
use crate::simd::mul_add;
use crate::{scalar_twiddle, FftRoots, FftScalar, ScalarBackend, SimdBackend};
#[inline(always)]
fn radix3_values<T: FftScalar, const INVERSE: bool>(
    x0: (T, T),
    x1: (T, T),
    x2: (T, T),
) -> ((T, T), (T, T), (T, T)) {
    let half = T::HALF;
    let scale = T::SQRT3_OVER_2;
    let direction = if INVERSE { -T::one() } else { T::one() };
    let sum_re = x1.0 + x2.0;
    let sum_im = x1.1 + x2.1;
    let difference_re = x1.0 - x2.0;
    let difference_im = x1.1 - x2.1;
    let even_re = x0.0 - sum_re * half;
    let even_im = x0.1 - sum_im * half;
    let odd_re = difference_im * scale * direction;
    let odd_im = -difference_re * scale * direction;
    (
        (x0.0 + sum_re, x0.1 + sum_im),
        (even_re + odd_re, even_im + odd_im),
        (even_re - odd_re, even_im - odd_im),
    )
}

// Six-step 9x9 decomposition. Each radix-9 pass transforms nine independent
// rows at once, so the SIMD lanes span rows even when each individual 9-point
// transform has no long inner dimension.
pub(crate) struct Radix9Square<T, const N: usize, const INVERSE: bool>(
    core::marker::PhantomData<T>,
);

#[derive(Copy, Clone)]
struct ComplexVector<V: Copy> {
    re: V,
    im: V,
}

#[inline(always)]
fn vector_radix3<T: FftScalar, B: SimdBackend<T>, const INVERSE: bool>(
    x0: ComplexVector<B::Vector>,
    x1: ComplexVector<B::Vector>,
    x2: ComplexVector<B::Vector>,
) -> [ComplexVector<B::Vector>; 3] {
    let zero = B::splat(T::zero());
    let sum_re = B::add(x1.re, x2.re);
    let sum_im = B::add(x1.im, x2.im);
    let difference_re = B::sub(x1.re, x2.re);
    let difference_im = B::sub(x1.im, x2.im);
    let half = B::splat(T::HALF);
    let even_re = B::mul_add(B::sub(zero, sum_re), half, x0.re);
    let even_im = B::mul_add(B::sub(zero, sum_im), half, x0.im);
    let direction = if INVERSE { -T::one() } else { T::one() };
    let scale = B::splat(T::SQRT3_OVER_2 * direction);
    let odd_re = B::mul(difference_im, scale);
    let odd_im = B::mul(B::sub(zero, difference_re), scale);
    [
        ComplexVector {
            re: B::add(x0.re, sum_re),
            im: B::add(x0.im, sum_im),
        },
        ComplexVector {
            re: B::add(even_re, odd_re),
            im: B::add(even_im, odd_im),
        },
        ComplexVector {
            re: B::sub(even_re, odd_re),
            im: B::sub(even_im, odd_im),
        },
    ]
}

// A const-data 9-point kernel: the three nontrivial twiddles are fixed at
// compile time, while its generic backend runs the same butterfly on SIMD
// batches or scalar tails.
struct Butterfly9<T, const N: usize, const INVERSE: bool>(core::marker::PhantomData<T>);

impl<T: FftRoots<N>, const N: usize, const INVERSE: bool> Butterfly9<T, N, INVERSE> {
    const TWIDDLE_RE: [T; 3] = [
        <T as FftRoots<N>>::ROOT_RE[N / 9],
        <T as FftRoots<N>>::ROOT_RE[2 * N / 9],
        <T as FftRoots<N>>::ROOT_RE[4 * N / 9],
    ];
    const TWIDDLE_IM: [T; 3] = [
        <T as FftRoots<N>>::ROOT_IM[N / 9],
        <T as FftRoots<N>>::ROOT_IM[2 * N / 9],
        <T as FftRoots<N>>::ROOT_IM[4 * N / 9],
    ];

    #[inline(always)]
    fn multiply<B: SimdBackend<T>>(
        value: ComplexVector<B::Vector>,
        twiddle: usize,
    ) -> ComplexVector<B::Vector> {
        let zero = B::splat(T::zero());
        let wr = B::splat(Self::TWIDDLE_RE[twiddle]);
        let raw_wi = Self::TWIDDLE_IM[twiddle];
        let wi = B::splat(if INVERSE { raw_wi } else { -raw_wi });
        ComplexVector {
            re: B::mul_add(value.re, wr, B::mul(value.im, B::sub(zero, wi))),
            im: B::mul_add(value.im, wr, B::mul(value.re, wi)),
        }
    }

    #[inline(always)]
    fn apply<B: SimdBackend<T>>(
        values: [ComplexVector<B::Vector>; 9],
    ) -> [ComplexVector<B::Vector>; 9] {
        let mid0 = vector_radix3::<T, B, INVERSE>(values[0], values[3], values[6]);
        let mut mid1 = vector_radix3::<T, B, INVERSE>(values[1], values[4], values[7]);
        let mut mid2 = vector_radix3::<T, B, INVERSE>(values[2], values[5], values[8]);

        mid1[1] = Self::multiply::<B>(mid1[1], 0);
        mid1[2] = Self::multiply::<B>(mid1[2], 1);
        mid2[1] = Self::multiply::<B>(mid2[1], 1);
        mid2[2] = Self::multiply::<B>(mid2[2], 2);

        let row0 = vector_radix3::<T, B, INVERSE>(mid0[0], mid1[0], mid2[0]);
        let row1 = vector_radix3::<T, B, INVERSE>(mid0[1], mid1[1], mid2[1]);
        let row2 = vector_radix3::<T, B, INVERSE>(mid0[2], mid1[2], mid2[2]);

        [
            row0[0], row1[0], row2[0], row0[1], row1[1], row2[1], row0[2], row1[2], row2[2],
        ]
    }
}

impl<T: FftRoots<N>, const N: usize, const INVERSE: bool> Radix9Square<T, N, INVERSE> {
    const TWIDDLE_RE: [T; 81] = Self::twiddles(&T::ROOT_RE);
    const TWIDDLE_IM: [T; 81] = Self::twiddles(&T::ROOT_IM);

    const fn twiddles(roots: &[T; N]) -> [T; 81] {
        let mut values = [roots[0]; 81];
        let mut row = 0;
        while row < 9 {
            let mut column = 0;
            while column < 9 {
                values[row * 9 + column] = roots[(row * column) % N];
                column += 1;
            }
            row += 1;
        }
        values
    }

    #[inline(always)]
    pub(crate) fn split(input: Split<T, N>) -> Split<T, N> {
        let input = CooleyBuffer::from_split(input);
        let mut first_pass = CooleyBuffer::uninit();

        // The input is row-major as nine rows of nine values. For each column,
        // run a 9-point transform down the rows, batching adjacent columns in
        // SIMD lanes. root_scale = 0 omits the between-pass twiddle here.
        Self::combine_pass::<T::Simd>(&input, &mut first_pass);

        let mut second_pass = CooleyBuffer::uninit();
        let mut row = 0;
        while row < 9 {
            let mut column = 0;
            while column < 9 {
                let source = column * 9 + row;
                let destination = row * 9 + column;
                let twiddle_index = destination;
                let twiddle_re = Self::TWIDDLE_RE[twiddle_index];
                let raw_twiddle_im = Self::TWIDDLE_IM[twiddle_index];
                let twiddle_im = if INVERSE {
                    raw_twiddle_im
                } else {
                    -raw_twiddle_im
                };
                let value_re = first_pass.read_re(source);
                let value_im = first_pass.read_im(source);
                second_pass.write_re(
                    destination,
                    mul_add(value_re, twiddle_re, -value_im * twiddle_im),
                );
                second_pass.write_im(
                    destination,
                    mul_add(value_im, twiddle_re, value_re * twiddle_im),
                );
                column += 1;
            }
            row += 1;
        }

        let mut output = CooleyBuffer::uninit();
        // The transpose above makes each second-dimension 9-point FFT a row
        // batch too. The resulting [frequency_row][frequency_column] order is
        // the natural one-dimensional FFT order.
        Self::combine_pass::<T::Simd>(&second_pass, &mut output);
        output.into_split()
    }

    #[inline(always)]
    fn combine_pass<B: SimdBackend<T>>(
        input: &CooleyBuffer<T, N>,
        output: &mut CooleyBuffer<T, N>,
    ) {
        let lanes = B::LANES;
        let input_re = input.re.as_ptr().cast::<T>();
        let input_im = input.im.as_ptr().cast::<T>();
        let output_re = output.re.as_mut_ptr().cast::<T>();
        let output_im = output.im.as_mut_ptr().cast::<T>();
        let zero = B::splat(T::zero());
        let mut q = 0;
        while q + lanes <= 9 {
            let mut values = [ComplexVector { re: zero, im: zero }; 9];
            let mut branch = 0;
            while branch < 9 {
                let index = branch * 9 + q;
                // SAFETY: q + lanes <= 9, so this branch has a complete
                // contiguous SIMD batch of initialized input values.
                unsafe {
                    values[branch] = ComplexVector {
                        re: B::load(input_re.add(index)),
                        im: B::load(input_im.add(index)),
                    };
                }
                branch += 1;
            }

            let transformed = Butterfly9::<T, N, INVERSE>::apply::<B>(values);
            branch = 0;
            while branch < 9 {
                let index = branch * 9 + q;
                // SAFETY: each output branch reserves q..q+lanes slots and
                // distinct branches occupy disjoint ranges.
                unsafe {
                    B::store(output_re.add(index), transformed[branch].re);
                    B::store(output_im.add(index), transformed[branch].im);
                }
                branch += 1;
            }
            q += lanes;
        }

        while q < 9 {
            let mut values = [ComplexVector {
                re: [T::zero(); 1],
                im: [T::zero(); 1],
            }; 9];
            let mut branch = 0;
            while branch < 9 {
                let index = branch * 9 + q;
                values[branch] = ComplexVector {
                    re: [input.read_re(index)],
                    im: [input.read_im(index)],
                };
                branch += 1;
            }
            let transformed = Butterfly9::<T, N, INVERSE>::apply::<ScalarBackend<T>>(values);
            branch = 0;
            while branch < 9 {
                let index = branch * 9 + q;
                output.write_re(index, transformed[branch].re[0]);
                output.write_im(index, transformed[branch].im[0]);
                branch += 1;
            }
            q += 1;
        }
    }
}

// Decompose lengths of the form 3 * 2^m into three strided power-of-two FFTs,
// then combine them with a radix-3 butterfly. The fixed-capacity buffers keep
// this generic without requiring `[T; N / 3]` (which Rust cannot express).
pub(crate) struct Radix3PowerOfTwo<const N: usize, const INVERSE: bool>;

impl<const N: usize, const INVERSE: bool> Radix3PowerOfTwo<N, INVERSE> {
    #[inline(always)]
    fn radix2<T: FftRoots<N>>(mut values: Split<T, N>, len: usize) -> Split<T, N> {
        let zero = T::zero();
        let mut permuted = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut i = 0;
        while i < len {
            let mut source = i;
            let mut reversed = 0;
            let mut bit = 0;
            while bit < len.trailing_zeros() {
                reversed = (reversed << 1) | (source & 1);
                source >>= 1;
                bit += 1;
            }
            permuted.re[i] = values.re[reversed];
            permuted.im[i] = values.im[reversed];
            i += 1;
        }
        values = permuted;

        let mut stage_len = 2;
        while stage_len <= len {
            let half = stage_len / 2;
            // The sub-FFT roots are W_(N/3), represented by the parent
            // table W_N, so stage twiddles use N / stage_len.
            let root_scale = N / stage_len;
            let mut base = 0;
            while base < len {
                let mut j = 0;
                while j < half {
                    let a = base + j;
                    let b = a + half;
                    let tw = scalar_twiddle::<N, INVERSE, T>(j * root_scale);
                    let tr = mul_add(values.re[b], tw.re, -values.im[b] * tw.im);
                    let ti = mul_add(values.im[b], tw.re, values.re[b] * tw.im);
                    let ar = values.re[a];
                    let ai = values.im[a];
                    values.re[a] = ar + tr;
                    values.im[a] = ai + ti;
                    values.re[b] = ar - tr;
                    values.im[b] = ai - ti;
                    j += 1;
                }
                base += stage_len;
            }
            stage_len *= 2;
        }
        values
    }

    #[inline(always)]
    pub(crate) fn split<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        let zero = T::zero();
        let len = N / 3;
        let mut row0 = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut row1 = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut row2 = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut j = 0;
        while j < len {
            row0.re[j] = input.re[3 * j];
            row0.im[j] = input.im[3 * j];
            row1.re[j] = input.re[3 * j + 1];
            row1.im[j] = input.im[3 * j + 1];
            row2.re[j] = input.re[3 * j + 2];
            row2.im[j] = input.im[3 * j + 2];
            j += 1;
        }
        let row0 = Self::radix2(row0, len);
        let row1 = Self::radix2(row1, len);
        let row2 = Self::radix2(row2, len);

        let mut output = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut k = 0;
        while k < len {
            let tw1 = scalar_twiddle::<N, INVERSE, T>(k);
            let tw2 = scalar_twiddle::<N, INVERSE, T>(2 * k);
            let x0 = (row0.re[k], row0.im[k]);
            let x1 = (
                mul_add(row1.re[k], tw1.re, -row1.im[k] * tw1.im),
                mul_add(row1.im[k], tw1.re, row1.re[k] * tw1.im),
            );
            let x2 = (
                mul_add(row2.re[k], tw2.re, -row2.im[k] * tw2.im),
                mul_add(row2.im[k], tw2.re, row2.re[k] * tw2.im),
            );
            let values = radix3_values::<T, INVERSE>(x0, x1, x2);
            output.re[k] = values.0 .0;
            output.im[k] = values.0 .1;
            output.re[k + len] = values.1 .0;
            output.im[k + len] = values.1 .1;
            output.re[k + 2 * len] = values.2 .0;
            output.im[k + 2 * len] = values.2 .1;
            k += 1;
        }
        output
    }
}
