//! Run with cargo bench, or FFT_SIZES=21,33 cargo bench.
use monarch_butterfly::{fft, ifft, FftRoots, FftScalar};
use num_complex::Complex;
use rustfft::{FftDirection, FftNum, FftPlanner};
use std::hint::black_box;
use std::time::{Duration, Instant};

mod support;

#[repr(align(64))]
struct Aligned<T, const N: usize>([Complex<T>; N]);

// Use the same optimizer barriers and caller buffers for both transforms.
#[inline(never)]
fn measure<T, const N: usize>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
    mut transform: impl FnMut(&[Complex<T>; N], &mut [Complex<T>; N]),
) -> f64 {
    let mut run = |iterations| {
        let start = Instant::now();
        for _ in 0..iterations {
            transform(black_box(input), black_box(&mut *output));
            black_box(&*output);
        }
        start.elapsed()
    };
    let mut iterations = 1u64;
    while run(iterations) < Duration::from_millis(5) {
        iterations *= 2;
    }
    let mut samples = [0.0; 3];
    for sample in &mut samples {
        *sample = run(iterations).as_nanos() as f64 / iterations as f64;
    }
    samples.sort_by(f64::total_cmp);
    samples[1]
}

fn compare<T: FftRoots<N> + FftNum, const N: usize, const INVERSE: bool>(trial: Option<usize>) {
    let cast = <T as FftScalar>::from_f64;
    let input = Aligned(std::array::from_fn(|i| {
        let i = cast(i as f64);
        Complex::new(i * cast(0.1) + cast(0.25), -(i * cast(0.05) + cast(0.1)))
    }));
    let zero = Complex::new(T::zero(), T::zero());
    let mut output = Aligned([zero; N]);
    let direction = if INVERSE {
        FftDirection::Inverse
    } else {
        FftDirection::Forward
    };
    // A separate perf-stat launch runs only the requested Monarch case.
    // Keep the regular paired measurements and reference setup out of it.
    if N >= 256 {
        if let Ok(case) = std::env::var("FFT_PROFILE") {
            let precision = std::any::type_name::<T>();
            if case == format!("{N},{precision},{direction:?}") {
                for _ in 0..2048 {
                    let x = black_box(&input.0);
                    let y = black_box(&mut output.0);
                    if INVERSE {
                        ifft::<N, _>(x, y);
                    } else {
                        fft::<N, _>(x, y);
                    }
                    black_box(&output.0);
                }
                println!("{case},2048");
            }
            return;
        }
    }
    let plan = match std::env::var("FFT_REFERENCE").as_deref() {
        Err(std::env::VarError::NotPresent) | Ok("auto") => {
            FftPlanner::<T>::new().plan_fft(N, direction)
        }
        #[cfg(target_arch = "x86_64")]
        Ok("sse") => rustfft::FftPlannerSse::<T>::new()
            .expect("RustFFT SSE requires SSE4.1")
            .plan_fft(N, direction),
        _ => panic!("expected FFT_REFERENCE=auto or sse (x86_64 with SSE4.1)"),
    };
    let mut scratch = vec![zero; plan.get_immutable_scratch_len()];
    let mut expected = input.0;
    plan.process(&mut expected);
    let tolerance = if size_of::<T>() == 4 {
        cast(1e-3)
    } else {
        cast(1e-8)
    };

    let mut times = [0.0; 2];
    let mut order = [0, 1];
    if trial.unwrap_or_default() % 2 == 1 {
        order.reverse();
    }
    for library in order {
        output.0.fill(zero);
        times[library] = if library == 0 {
            measure(&input.0, &mut output.0, |x, y| {
                if INVERSE {
                    ifft::<N, _>(x, y)
                } else {
                    fft::<N, _>(x, y)
                }
            })
        } else {
            measure(&input.0, &mut output.0, |x, y| {
                plan.process_immutable_with_scratch(x, y, &mut scratch)
            })
        };
        for (got, want) in output.0.iter().zip(expected) {
            assert!(
                (*got - want).norm() <= tolerance * (T::one() + want.norm()),
                "incorrect result at size {N}, {direction:?}, library {library}"
            );
        }
    }
    let [monarch, rustfft] = times;
    let precision = std::any::type_name::<T>();
    let direction = if INVERSE { "inverse" } else { "forward" };
    if trial.is_some() {
        println!("{N},{precision},{direction},{monarch:.6},{rustfft:.6}");
    } else {
        println!(
            "{N:>4}  {precision}  {direction}  {monarch:>10.2}  {rustfft:>10.2}  {:>7.3}",
            monarch / rustfft
        );
    }
}

fn run<const N: usize>(trial: Option<usize>) {
    compare::<f32, N, false>(trial);
    compare::<f32, N, true>(trial);
    compare::<f64, N, false>(trial);
    compare::<f64, N, true>(trial);
}

fn main() {
    // CI alternates the order across launches and saves the raw timings.
    let trial = std::env::var("FFT_TRIAL").ok().map(|n| n.parse().unwrap());
    if trial.is_none() {
        println!("Time in ns per transform. Ratios below 1 favor Monarch.");
        println!("   N  type direction  Monarch ns  RustFFT ns    ratio");
    }
    support::for_sizes!("8,21,33,64,192", run, trial);
}
