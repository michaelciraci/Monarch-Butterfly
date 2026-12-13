// Used only in a temporary benchmark build against a pre-slice API revision.
use monarch_butterfly::{FftRoots, fft, ifft};
use num_complex::Complex;

#[inline(always)]
pub fn by_value<const N: usize, const INVERSE: bool, T: FftRoots<N>>(
    input: [Complex<T>; N],
) -> [Complex<T>; N] {
    if INVERSE {
        ifft::<N, _, _>(input)
    } else {
        fft::<N, _, _>(input)
    }
}

#[allow(dead_code)] // Only the focused stability driver needs this entry point.
#[inline(always)]
pub fn borrowed<const N: usize, const INVERSE: bool, T: FftRoots<N>>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    *output = if INVERSE {
        ifft::<N, _, _>(input)
    } else {
        fft::<N, _, _>(input)
    };
}
