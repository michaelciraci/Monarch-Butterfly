#![cfg(all(
    feature = "simd-audit-avx",
    target_arch = "x86_64",
    target_feature = "avx"
))]

use monarch_butterfly::{fft, ifft};
use num_complex::Complex;
use rustfft::{FftDirection, FftPlannerScalar};

// Use RustFFT's scalar reference so Miri does not depend on RustFFT's SIMD loads.
macro_rules! compare_against_rustfft {
    ($test:ident, $n:expr) => {
        #[test]
        fn $test() {
            macro_rules! check_precision {
                ($scalar:ty, $tolerance:expr) => {{
                    let input: Vec<_> = (0..$n)
                        .map(|i| {
                            Complex::<$scalar>::new(i as $scalar + 7.0, (i * i % 31) as $scalar)
                        })
                        .collect();
                    for inverse in [false, true] {
                        let mut actual = [Complex::default(); $n];
                        if inverse {
                            ifft::<$n, _>(&input, &mut actual);
                        } else {
                            fft::<$n, _>(&input, &mut actual);
                        }
                        let mut expected = input.clone();
                        let direction = if inverse {
                            FftDirection::Inverse
                        } else {
                            FftDirection::Forward
                        };
                        FftPlannerScalar::<$scalar>::new()
                            .plan_fft($n, direction)
                            .process(&mut expected);
                        for (i, (a, b)) in actual.iter().zip(&expected).enumerate() {
                            let error = (*a - *b).norm() as f64;
                            let scale = (b.norm() as f64).max(1.0);
                            assert!(
                                error <= $tolerance * scale,
                                "size {} bin {}: {:?} vs {:?}",
                                $n,
                                i,
                                a,
                                b
                            );
                        }
                    }
                }};
            }
            check_precision!(f32, 1e-3);
            check_precision!(f64, 1e-8);
        }
    };
}

compare_against_rustfft!(size_5, 5);
compare_against_rustfft!(size_16, 16);
compare_against_rustfft!(size_17, 17);
compare_against_rustfft!(size_20, 20);
compare_against_rustfft!(size_31, 31);
compare_against_rustfft!(size_32, 32);
compare_against_rustfft!(size_48, 48);
compare_against_rustfft!(size_53, 53);
compare_against_rustfft!(size_64, 64);
compare_against_rustfft!(size_68, 68);
compare_against_rustfft!(size_72, 72);
compare_against_rustfft!(size_81, 81);
compare_against_rustfft!(size_96, 96);
compare_against_rustfft!(size_128, 128);
compare_against_rustfft!(size_160, 160);
compare_against_rustfft!(size_176, 176);
compare_against_rustfft!(size_192, 192);
compare_against_rustfft!(size_193, 193);
compare_against_rustfft!(size_200, 200);
