use monarch_butterfly::{Complex, FftScalar, fft, ifft};
use rustfft::{FftNum, FftPlanner};
use std::iter::Sum;

/// Checks `fft` and `ifft` of one length, in f32 and f64.
macro_rules! compare_with_rustfft {
    ($name:ident, $n:literal) => {
        #[test]
        fn $name() {
            crate::support::compare::<$n, f32>(2e-6);
            crate::support::compare::<$n, f64>(1e-14);
        }
    };
}
pub(crate) use compare_with_rustfft;

pub fn compare<const N: usize, T: FftScalar + FftNum + Sum>(tolerance: T) {
    let number = |i| T::from_usize(i).unwrap();
    let input: Vec<_> = (0..N)
        .map(|i| Complex::new(number(i * 13 % 31), number((i * i + 1) % 17)))
        .collect();
    let mut output = vec![Complex::from(T::nan()); N];

    fft::<N, T>(&input, &mut output);
    let mut expected = input.clone();
    FftPlanner::new().plan_fft_forward(N).process(&mut expected);
    let error = relative_error(&output, &expected);
    assert!(
        error < tolerance,
        "fft error {error:?}, limit {tolerance:?}"
    );

    output.fill(Complex::from(T::nan()));
    ifft::<N, T>(&input, &mut output);
    let mut expected = input.clone();
    FftPlanner::new().plan_fft_inverse(N).process(&mut expected);
    let error = relative_error(&output, &expected);
    assert!(
        error < tolerance,
        "ifft error {error:?}, limit {tolerance:?}"
    );
}

fn relative_error<T: FftScalar + Sum>(actual: &[Complex<T>], expected: &[Complex<T>]) -> T {
    let wrong: T = actual
        .iter()
        .zip(expected)
        .map(|(a, b)| (a - b).norm_sqr())
        .sum();
    let total: T = expected.iter().map(|x| x.norm_sqr()).sum();
    (wrong / total).sqrt()
}
