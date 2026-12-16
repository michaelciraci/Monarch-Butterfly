use monarch_butterfly::{fft, ifft};
use num_complex::Complex;

type Transform<T> = fn(&[Complex<T>], &mut [Complex<T>]);

#[test]
fn test_butterfly_2() {
    let mut output = [Complex::default(); 2];
    fft::<2, _>(
        &[Complex::new(1.0_f32, 0.0), Complex::new(2.0, 0.0)],
        &mut output,
    );
    assert_eq!(output, [Complex::new(3.0, 0.0), Complex::new(-1.0, 0.0)]);
}

#[test]
fn round_trip_complex_f32() {
    let input: [Complex<f32>; 15] =
        core::array::from_fn(|i| Complex::new((i % 7) as f32, (i % 3) as f32));
    let mut spectrum = [Complex::default(); 15];
    let mut output = [Complex::default(); 15];
    fft::<15, _>(&input, &mut spectrum);
    ifft::<15, _>(&spectrum, &mut output);
    for (actual, sample) in output.iter().zip(input) {
        assert!((*actual - sample * 15.0).norm() < 1e-4);
    }
}

#[test]
fn prime_13_complex_impulse() {
    let mut input = [Complex::new(0.0_f32, 0.0); 13];
    input[5] = Complex::new(0.5, -1.0);
    let mut spectrum = [Complex::default(); 13];
    for (transform, sign) in [
        (fft::<13, f32> as Transform<f32>, -1.0),
        (ifft::<13, f32>, 1.0),
    ] {
        transform(&input, &mut spectrum);
        for (k, bin) in spectrum.iter().enumerate() {
            let angle = sign * core::f64::consts::TAU * (5 * k) as f64 / 13.0;
            let expected = Complex::new(0.5, -1.0) * Complex::from_polar(1.0, angle);
            assert!((Complex::new(bin.re as f64, bin.im as f64) - expected).norm() < 2e-7);
        }
    }
}

#[test]
fn test_butterfly_4() {
    let mut output = [Complex::default(); 4];
    fft::<4, _>(
        &[
            Complex::new(1.0_f32, 0.0),
            Complex::new(2.0, 0.0),
            Complex::new(3.0, 0.0),
            Complex::new(4.0, 0.0),
        ],
        &mut output,
    );
    assert_eq!(
        output,
        [
            Complex::new(10.0, 0.0),
            Complex::new(-2.0, 2.0),
            Complex::new(-2.0, 0.0),
            Complex::new(-2.0, -2.0),
        ]
    );
}

#[test]
fn writes_only_the_requested_subslice_and_reuses_it() {
    let sentinel = Complex::new(-3.0_f32, 7.0);
    let mut buffer = [sentinel; 10];
    let mut input = [Complex::ZERO; 8];
    input[0] = Complex::new(1.0, 0.0);
    fft::<8, _>(&input, &mut buffer[1..9]);
    assert_eq!(buffer[1..9], [input[0]; 8]);
    ifft::<8, _>(&[Complex::ZERO; 8], &mut buffer[1..9]);
    assert_eq!(buffer[1..9], [Complex::ZERO; 8]);
    assert_eq!([buffer[0], buffer[9]], [sentinel; 2]);
}

#[test]
fn rejects_wrong_lengths_before_writing() {
    for transform in [fft::<4, f32> as Transform<f32>, ifft::<4, f32>] {
        for (input_len, output_len) in [(3, 4), (5, 4), (4, 3), (4, 5)] {
            let mut output = [Complex::new(1.0, 2.0); 5];
            let original = output;
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                transform(&[Complex::ZERO; 5][..input_len], &mut output[..output_len]);
            }));
            assert!(result.is_err());
            assert_eq!(output, original);
        }
    }
}
