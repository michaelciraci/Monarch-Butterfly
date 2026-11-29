use num_complex::Complex;
use rustfft::{FftNum, FftPlanner};
use std::hint::black_box;
use std::time::{Duration, Instant};

fn measure<T: FftNum>(size: usize, inverse: bool, budget: Duration, rounds: usize) -> Vec<f64> {
    let mut planner = FftPlanner::<T>::new();
    let fft = if inverse {
        planner.plan_fft_inverse(size)
    } else {
        planner.plan_fft_forward(size)
    };
    let input: Vec<_> = (0..size)
        .map(|i| {
            Complex::new(
                T::from_f64(i as f64 * 0.1 + 0.25).unwrap(),
                T::from_f64(-(i as f64 * 0.05 + 0.1)).unwrap(),
            )
        })
        .collect();
    let mut buffer = input.clone();
    let mut scratch = vec![Complex::new(T::zero(), T::zero()); fft.get_inplace_scratch_len()];
    let mut run = |iterations: u64| {
        let start = Instant::now();
        for _ in 0..iterations {
            buffer.copy_from_slice(black_box(&input));
            fft.process_with_scratch(black_box(&mut buffer), black_box(&mut scratch));
            black_box(&buffer);
        }
        start.elapsed()
    };
    let warmup = Instant::now();
    while warmup.elapsed() < Duration::from_millis(500) {
        run(1000);
    }
    let mut iterations = 1u64;
    loop {
        let elapsed = run(iterations).as_nanos().max(1);
        if elapsed >= budget.as_nanos() {
            break;
        }
        iterations = iterations.saturating_mul((budget.as_nanos() / elapsed).clamp(2, 32) as u64);
        assert!(iterations < u64::MAX, "calibration overflow");
    }
    (0..rounds)
        .map(|_| run(iterations).as_nanos() as f64 / iterations as f64)
        .collect()
}

fn main() {
    let mut args = std::env::args().skip(1);
    let sizes = args.next().expect("sizes");
    let budget = Duration::from_millis(
        args.next()
            .expect("budget")
            .parse()
            .expect("invalid budget"),
    );
    let rounds: usize = args
        .next()
        .expect("rounds")
        .parse()
        .expect("invalid rounds");
    assert!(budget > Duration::ZERO && rounds > 0 && args.next().is_none());
    println!("size,precision,direction,ns_per_transform");
    for size in sizes
        .split(',')
        .map(|s| s.parse::<usize>().expect("invalid size"))
    {
        for (precision, inverse) in [("f32", false), ("f32", true), ("f64", false), ("f64", true)] {
            let mut samples = if precision == "f32" {
                measure::<f32>(size, inverse, budget, rounds)
            } else {
                measure::<f64>(size, inverse, budget, rounds)
            };
            samples.sort_by(f64::total_cmp);
            let middle = samples.len() / 2;
            let median = if samples.len().is_multiple_of(2) {
                (samples[middle - 1] + samples[middle]) / 2.0
            } else {
                samples[middle]
            };
            println!(
                "{size},{precision},{},{median:.6}",
                if inverse { "inverse" } else { "forward" }
            );
        }
    }
}
