//! Compares `fft` and `ifft` with RustFFT. `FFT_SIZES=21,33 cargo test --test accuracy`
//! picks other lengths.
use monarch_butterfly::{Complex, FftScalar, fft, ifft};
use rustfft::{FftDirection, FftNum, FftPlanner};

mod support;

fn compare<const N: usize, T: FftScalar + FftNum>(tolerance: f64) {
    let sample = |re, im| Complex::new(T::from_f64(re).unwrap(), T::from_f64(im).unwrap());
    let energy = |x: Complex<T>| x.norm_sqr().to_f64().unwrap();

    let noise: Vec<_> = (0..N)
        .map(|i| sample((i * 13 % 31) as f64 - 15.0, (i * i % 17) as f64 - 8.0))
        .collect();
    let mut impulse = vec![sample(0.0, 0.0); N];
    impulse[N / 4] = sample(0.75, -0.25);

    for (signal, input) in [("noise", noise), ("impulse", impulse)] {
        for direction in [FftDirection::Forward, FftDirection::Inverse] {
            let mut actual = vec![sample(f64::NAN, f64::NAN); N];
            match direction {
                FftDirection::Forward => fft::<N, T>(&input, &mut actual),
                FftDirection::Inverse => ifft::<N, T>(&input, &mut actual),
            }
            let mut expected = input.clone();
            FftPlanner::new()
                .plan_fft(N, direction)
                .process(&mut expected);

            let wrong: f64 = actual
                .iter()
                .zip(&expected)
                .map(|(a, b)| energy(a - b))
                .sum();
            let total: f64 = expected.iter().map(|&x| energy(x)).sum();
            let error = (wrong / total).sqrt();
            assert!(
                error < tolerance,
                "{} {direction:?} length {N}, {signal}: relative error {error:e} must be below {tolerance:e}",
                core::any::type_name::<T>()
            );
        }
    }
}

fn check<const N: usize>() {
    // Rounding errors add up in large primes, such as 2879.
    compare::<N, f32>(if N > 200 { 2e-6 } else { 1e-6 });
    compare::<N, f64>(1e-14);
}

fn check_all() {
    support::for_sizes!(
        "1,2,7,9,12,17,21,27,33,35,55,64,81,96,109,128,162,181,192,200",
        check
    );
}

#[test]
fn matches_rustfft_on_a_small_stack() {
    // WebAssembly has no threads.
    if cfg!(target_family = "wasm") {
        return check_all();
    }
    // Padded large primes need the most, 640 KiB for 9839 in f64.
    let thread = std::thread::Builder::new().stack_size(1024 * 1024);
    thread.spawn(check_all).unwrap().join().unwrap();
}
