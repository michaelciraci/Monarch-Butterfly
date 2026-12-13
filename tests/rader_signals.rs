#![cfg(all(feature = "experimental-rader", not(feature = "force-direct-primes")))]

use monarch_butterfly::{fft, ifft};
use num_complex::Complex;

macro_rules! check_signals {
    ($name:ident, $n:expr, $scalar:ty, $tol:expr) => {
        #[test]
        fn $name() {
            for impulse in [false, true] {
                for inverse in [false, true] {
                    let input: Vec<Complex<$scalar>> = (0..$n)
                        .map(|i| {
                            if impulse {
                                if i == $n / 3 {
                                    Complex::new(0.75, -0.5)
                                } else {
                                    Complex::new(0.0, 0.0)
                                }
                            } else {
                                let re = ((i * 37 + 11) % 101) as $scalar / 50.0 - 1.0;
                                let im = ((i * i * 13 + 7) % 103) as $scalar / 51.0 - 1.0;
                                Complex::new(re, im)
                            }
                        })
                        .collect();
                    let mut actual = [Complex::default(); $n];
                    if inverse {
                        ifft::<$n, _>(&input, &mut actual);
                    } else {
                        fft::<$n, _>(&input, &mut actual);
                    }
                    let mut expected = input;
                    let mut planner = rustfft::FftPlanner::<$scalar>::new();
                    let plan = if inverse {
                        planner.plan_fft_inverse($n)
                    } else {
                        planner.plan_fft_forward($n)
                    };
                    plan.process(&mut expected);
                    for (index, (a, b)) in actual.iter().zip(expected).enumerate() {
                        let error = (a.re - b.re).abs().max((a.im - b.im).abs());
                        let scale = 1.0 + b.re.abs().max(b.im.abs());
                        assert!(
                            error <= $tol * scale,
                            "N={}, inverse={}, impulse={}, index={}, error={}",
                            $n,
                            inverse,
                            impulse,
                            index,
                            error
                        );
                    }
                }
            }
        }
    };
}

check_signals!(radix_three_f32, 109, f32, 0.0002);
check_signals!(radix_three_f64, 109, f64, 1e-10);
check_signals!(radix_five_f32, 181, f32, 0.0002);
check_signals!(radix_five_f64, 181, f64, 1e-10);
check_signals!(radix_eleven_f32, 199, f32, 0.0002);
check_signals!(radix_eleven_f64, 199, f64, 1e-10);
