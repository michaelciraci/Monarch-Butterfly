// The historical scan consumes both arrays by value. Keep that workload
// separate from the matched benchmark that reuses the caller's buffers.
use monarch_butterfly::{FftRoots, fft, ifft};
use num_complex::Complex;

#[inline(always)]
pub fn by_value<const N: usize, const INVERSE: bool, T: FftRoots<N>>(
    input: [Complex<T>; N],
) -> [Complex<T>; N] {
    let mut output = [Complex::new(T::zero(), T::zero()); N];
    borrowed::<N, INVERSE, T>(&input, &mut output);
    output
}

#[inline(always)]
pub fn borrowed<const N: usize, const INVERSE: bool, T: FftRoots<N>>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    if INVERSE {
        ifft::<N, _>(input, output);
    } else {
        fft::<N, _>(input, output);
    }
}
