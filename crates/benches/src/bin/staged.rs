//! Lengths above 200, which the staged engine runs. See crates/benches/README.md.
//!
//! FFT_SIZES picks up to 20 lengths when compiling, and FFT_TRIALS the
//! number of paired trials against RustFFT when running.
use monarch_butterfly::{FftScalar, fft, ifft};
use num_complex::Complex;
use rustfft::num_traits::FromPrimitive;
use rustfft::{FftDirection, FftNum, FftPlanner};
use std::{
    hint::black_box,
    time::{Duration, Instant},
};

#[path = "../../../../benches/support/mod.rs"]
mod support;

type Kernel<T> = fn(&[Complex<T>], &mut [Complex<T>]);

fn measure(mut run: impl FnMut()) -> f64 {
    let mut count = 1;
    loop {
        let start = Instant::now();
        for _ in 0..count {
            run();
        }
        let elapsed = start.elapsed();
        if elapsed >= Duration::from_millis(3) {
            return elapsed.as_secs_f64() * 1e9 / count as f64;
        }
        count *= 2;
    }
}

fn study<T: FftNum + FftScalar>(n: usize, direction: FftDirection, run: Kernel<T>, trials: usize) {
    let precision = std::any::type_name::<T>();
    let zero = Complex::new(T::zero(), T::zero());
    let nan = Complex::new(T::nan(), T::nan());
    assert!(n > 200, "the planner may use another engine at {n}");
    let reference = FftPlanner::<T>::new().plan_fft(n, direction);
    let mut scratch = vec![zero; reference.get_immutable_scratch_len()];
    let mut seed = 123u32;
    let mut sample = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        <T as FromPrimitive>::from_f64(seed as f64 / 2147483648. - 1.).unwrap()
    };
    let x: Vec<_> = (0..n).map(|_| Complex::new(sample(), sample())).collect();
    let mut y = vec![nan; n];
    let mut expected = vec![zero; n];
    run(&x, &mut y);
    reference.process_immutable_with_scratch(&x, &mut expected, &mut scratch);
    let square = |z: Complex<T>| z.norm_sqr().to_f64().unwrap();
    let error: f64 = y.iter().zip(&expected).map(|(a, b)| square(a - b)).sum();
    let error = (error / expected.iter().map(|&z| square(z)).sum::<f64>()).sqrt();
    let bound = if size_of::<T>() == 4 { 1e-6 } else { 1e-14 };
    assert!(
        error < bound,
        "{n} {precision} {direction:?}: relative L2 error {error}"
    );
    for trial in 0..trials {
        let mut times = [0.0; 2];
        for i in [trial % 2, 1 - trial % 2] {
            times[i] = measure(|| {
                let (x, y) = (black_box(&x), black_box(&mut y));
                if i == 0 {
                    run(x, y);
                } else {
                    reference.process_immutable_with_scratch(x, y, &mut scratch);
                }
                black_box(y);
            });
        }
        println!(
            "{n},{precision},{direction:?},{},{:.3},{:.3}",
            trial + 1,
            times[0],
            times[1]
        );
    }
}

fn length<const N: usize>(trials: usize) {
    use FftDirection::{Forward, Inverse};
    study::<f32>(N, Forward, fft::<N, f32>, trials);
    study::<f32>(N, Inverse, ifft::<N, f32>, trials);
    study::<f64>(N, Forward, fft::<N, f64>, trials);
    study::<f64>(N, Inverse, ifft::<N, f64>, trials);
}

fn suite(trials: usize) {
    support::for_sizes!(
        "222,300,480,611,720,1000,1536,2310,4096,5555",
        length,
        trials
    );
}

fn main() {
    let trials = match std::env::var("FFT_TRIALS") {
        Ok(s) => s.parse::<usize>().expect("invalid trial count"),
        Err(_) => 12,
    };
    assert!(trials.is_multiple_of(2), "use an even number of trials");
    println!("size,precision,direction,trial,monarch_ns,rustfft_ns");
    suite(trials);
}

#[test]
fn matches_rustfft_on_small_stack() {
    std::thread::Builder::new()
        .stack_size(256 * 1024)
        .spawn(|| suite(0))
        .unwrap()
        .join()
        .unwrap();
}
