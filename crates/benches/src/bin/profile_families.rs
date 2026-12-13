//! Repeated single-case workloads for comparing FFT call stacks.
use num_complex::Complex;
use rustfft::{FftNum, FftPlanner, FftPlannerSse};
use std::hint::black_box;
use std::time::{Duration, Instant};

const BATCH: u64 = 1_000;

fn run<const N: usize, T: FftNum + monarch_butterfly::FftRoots<N>>(
    precision: &str,
    engine: &str,
    duration: Duration,
    tolerance: f64,
) {
    let input: [Complex<T>; N] = std::array::from_fn(|i| {
        Complex::new(
            <T as monarch_butterfly::FftScalar>::from_f64(i as f64 * 0.1 + 0.25),
            <T as monarch_butterfly::FftScalar>::from_f64(-(i as f64 * 0.05 + 0.1)),
        )
    });
    let reference = FftPlanner::<T>::new().plan_fft_forward(N);
    let fft = match engine {
        "monarch" | "rustfft-auto" => reference.clone(),
        "rustfft-sse" => FftPlannerSse::<T>::new()
            .expect("RustFFT SSE planner unavailable")
            .plan_fft_forward(N),
        _ => panic!("engine must be monarch, rustfft-auto, or rustfft-sse"),
    };
    let mut expected = input;
    let mut reference_scratch =
        vec![Complex::new(T::zero(), T::zero()); reference.get_inplace_scratch_len()];
    reference.process_with_scratch(&mut expected, &mut reference_scratch);
    let mut buffer = input;
    let mut scratch = vec![Complex::new(T::zero(), T::zero()); fft.get_inplace_scratch_len()];
    if engine == "monarch" {
        monarch_butterfly::fft::<N, _>(&input, &mut buffer);
    } else {
        fft.process_with_scratch(&mut buffer, &mut scratch);
    }
    for (i, (a, b)) in buffer.iter().zip(expected.iter()).enumerate() {
        let error = (*a - *b).norm().to_f64().unwrap();
        let scale = b.norm().to_f64().unwrap().max(1.0);
        assert!(
            error <= tolerance * scale,
            "incorrect FFT at {i}: {a:?} vs {b:?}"
        );
    }
    let mut iterations = 0u64;
    let start = Instant::now();
    if engine == "monarch" {
        while start.elapsed() < duration {
            for _ in 0..BATCH {
                monarch_butterfly::fft::<N, _>(black_box(&input), black_box(&mut buffer));
                black_box(&buffer);
            }
            iterations += BATCH;
        }
    } else {
        while start.elapsed() < duration {
            for _ in 0..BATCH {
                buffer.copy_from_slice(black_box(&input));
                fft.process_with_scratch(black_box(&mut buffer), black_box(&mut scratch));
                black_box(&buffer);
            }
            iterations += BATCH;
        }
    }
    let elapsed = start.elapsed();
    println!(
        "engine={engine},precision={precision},size={N},direction=forward,iterations={iterations},elapsed_ns={},ns_per_transform={:.3}",
        elapsed.as_nanos(),
        elapsed.as_nanos() as f64 / iterations as f64
    );
}

fn main() {
    let mut args = std::env::args().skip(1);
    let size: usize = args.next().expect("size").parse().expect("invalid size");
    let engine = args.next().expect("engine");
    let precision = args.next().expect("precision");
    let seconds: u64 = args
        .next()
        .expect("duration in seconds")
        .parse()
        .expect("invalid duration");
    assert!(seconds > 0 && args.next().is_none());
    let duration = Duration::from_secs(seconds);
    macro_rules! selected_size {
        ($n:literal) => {
            match precision.as_str() {
                "f32" => run::<$n, f32>(&precision, &engine, duration, 1e-4),
                "f64" => run::<$n, f64>(&precision, &engine, duration, 1e-10),
                _ => panic!("precision must be f32 or f64"),
            }
        };
    }
    match size {
        48 => selected_size!(48),
        72 => selected_size!(72),
        81 => selected_size!(81),
        128 => selected_size!(128),
        192 => selected_size!(192),
        193 => selected_size!(193),
        _ => panic!("size must be 48, 72, 81, 128, 192, or 193"),
    }
}
