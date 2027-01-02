use monarch_butterfly::{fft, ifft};
use num_complex::Complex;

type Transform<T> = fn(&[Complex<T>], &mut [Complex<T>]);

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
        for (input_len, output_len) in [
            (3, 4),
            (5, 4),
            (4, 3),
            (4, 5),
            (5, 5),
            (0, 4),
            (4, 0),
            (4, 8),
            (8, 4),
            (6, 6),
            (9, 9),
        ] {
            let mut output = [Complex::new(1.0, 2.0); 9];
            let original = output;
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                transform(&[Complex::ZERO; 9][..input_len], &mut output[..output_len]);
            }));
            assert!(result.is_err());
            assert_eq!(output, original);
        }
    }
}

#[test]
fn transforms_every_block() {
    fn check<const N: usize>() {
        for count in [0, 1, 2, 10] {
            let input: Vec<Complex<f32>> = (0..N * count)
                .map(|i| Complex::new((i * i % 31) as f32, (i * 7 % 13) as f32))
                .collect();
            for transform in [fft::<N, f32> as Transform<f32>, ifft::<N, f32>] {
                let mut output = vec![Complex::new(f32::NAN, f32::NAN); N * count];
                transform(&input, &mut output);
                for (input, output) in input
                    .as_chunks::<N>()
                    .0
                    .iter()
                    .zip(output.as_chunks::<N>().0)
                {
                    let mut single = [Complex::ZERO; N];
                    transform(input, &mut single);
                    assert_eq!(output, &single);
                }
            }
        }
    }
    check::<1>();
    check::<13>();
    check::<40>();
    check::<74>();
}
