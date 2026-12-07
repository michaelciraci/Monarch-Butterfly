//! A long-running, single-case workload for external CPU sampling.
use num_complex::Complex;
use rustfft::FftPlanner;
use std::hint::black_box;
use std::time::{Duration, Instant};

const N: usize = 192;
const BATCH: u64 = 1_000;

macro_rules! run {
    ($scalar:ty, $tolerance:expr, $engine:expr, $duration:expr) => {{
        let input: [Complex<$scalar>; N] = std::array::from_fn(|i| {
            Complex::new(i as $scalar * 0.1 + 0.25, -(i as $scalar * 0.05 + 0.1))
        });
        let fft = FftPlanner::<$scalar>::new().plan_fft_forward(N);
        let mut buffer = input;
        let mut scratch = vec![Complex::new(0.0, 0.0); fft.get_inplace_scratch_len()];
        fft.process_with_scratch(&mut buffer, &mut scratch);
        let actual = monarch_butterfly::fft::<N, _, _>(&input);
        for (i, (a, b)) in actual.iter().zip(buffer.iter()).enumerate() {
            let error = (*a - *b).norm() as f64;
            let scale = (b.norm() as f64).max(1.0);
            assert!(error <= $tolerance * scale, "incorrect FFT at {i}: {a:?} vs {b:?}");
        }
        let mut iterations = 0u64;
        let start = Instant::now();
        match $engine {
            "monarch" => while start.elapsed() < $duration {
                for _ in 0..BATCH {
                    black_box(monarch_butterfly::fft::<N, _, _>(black_box(&input)));
                }
                iterations += BATCH;
            },
            "rustfft" => while start.elapsed() < $duration {
                for _ in 0..BATCH {
                    buffer.copy_from_slice(black_box(&input));
                    fft.process_with_scratch(black_box(&mut buffer), black_box(&mut scratch));
                    black_box(&buffer);
                }
                iterations += BATCH;
            },
            _ => panic!("engine must be monarch or rustfft"),
        }
        let elapsed = start.elapsed();
        println!("engine={},precision={},size={N},direction=forward,iterations={iterations},elapsed_ns={},ns_per_transform={:.3}",
            $engine, stringify!($scalar), elapsed.as_nanos(), elapsed.as_nanos() as f64 / iterations as f64);
    }};
}

fn main() {
    let mut args = std::env::args().skip(1);
    let engine = args.next().expect("engine: monarch or rustfft");
    let precision = args.next().expect("precision: f32 or f64");
    let seconds: u64 = args
        .next()
        .expect("duration in seconds")
        .parse()
        .expect("invalid duration");
    assert!(seconds > 0 && args.next().is_none());
    let duration = Duration::from_secs(seconds);
    match precision.as_str() {
        "f32" => run!(f32, 1e-4, engine.as_str(), duration),
        "f64" => run!(f64, 1e-10, engine.as_str(), duration),
        _ => panic!("precision must be f32 or f64"),
    }
}
