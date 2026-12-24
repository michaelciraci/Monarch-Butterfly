//! The staged engine at any length. See crates/benches/README.md.
//!
//! FFT_SIZES picks up to 20 lengths when compiling, and FFT_TRIALS the
//! number of paired trials against RustFFT when running.
use monarch_butterfly::{plan, FftScalar, SimdBackend, Staged};
use num_complex::Complex;
use rustfft::{FftDirection, FftNum, FftPlanner};
use std::{
    hint::black_box,
    time::{Duration, Instant},
};

#[path = "../../../../benches/support/mod.rs"]
mod support;

const F32: usize = <<f32 as FftScalar>::Simd as SimdBackend<f32>>::LANES;
const F64: usize = <<f64 as FftScalar>::Simd as SimdBackend<f64>>::LANES;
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

fn study<T: FftNum + FftScalar, const W: usize>(
    n: usize,
    direction: FftDirection,
    run: Kernel<T>,
    trials: usize,
) {
    let precision = std::any::type_name::<T>();
    let zero = Complex::new(T::zero(), T::zero());
    let nan = Complex::new(T::nan(), T::nan());
    let first = plan(n, W, size_of::<Complex<T>>()).unwrap().radices[0];
    let rest = n / first;
    let reference = FftPlanner::<T>::new().plan_fft(n, direction);
    let mut scratch = vec![zero; reference.get_immutable_scratch_len()];
    let mut seed = 123u32;
    let mut sample = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        <T as FftScalar>::from_f64(seed as f64 / 2147483648. - 1.)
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
        "{n} {precision} {direction:?} {first}x{rest}: relative L2 error {error}"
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
            "{n},{precision},{direction:?},staged,{first},{rest},{},{:.3},{:.3}",
            trial + 1,
            times[0],
            times[1]
        );
    }
}

fn length<const N: usize>(trials: usize) {
    use FftDirection::{Forward, Inverse};
    macro_rules! run {
        ($t:ty, $w:ident, $direction:ident, $inv:literal) => {
            // Unused FFT_SIZES slots hold length 1, and some lengths have no
            // plan. Skip both, so that a build can cover a whole range.
            let kernel = const {
                if plan(N, $w, size_of::<Complex<$t>>()).is_some() {
                    Some(<$t as Staged>::staged::<N, $inv> as Kernel<$t>)
                } else {
                    None
                }
            };
            if let Some(kernel) = kernel {
                study::<$t, $w>(N, $direction, kernel, trials);
            }
        };
    }
    run!(f32, F32, Forward, false);
    run!(f32, F32, Inverse, true);
    run!(f64, F64, Forward, false);
    run!(f64, F64, Inverse, true);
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
    println!("size,precision,direction,algorithm,first,second,trial,monarch_ns,rustfft_ns");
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
