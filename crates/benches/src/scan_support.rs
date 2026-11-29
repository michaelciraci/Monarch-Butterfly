use monarch_butterfly::{fft, ifft};
use num_complex::Complex;
use std::hint::black_box;
use std::time::{Duration, Instant};

#[derive(Clone, Copy)]
pub struct Case {
    size: usize,
    precision: &'static str,
    direction: &'static str,
    measure: fn(u64) -> Duration,
}

pub fn cases<const N: usize>() -> [Case; 4] {
    [
        Case {
            size: N,
            precision: "f32",
            direction: "forward",
            measure: measure_f32::<N, false>,
        },
        Case {
            size: N,
            precision: "f32",
            direction: "inverse",
            measure: measure_f32::<N, true>,
        },
        Case {
            size: N,
            precision: "f64",
            direction: "forward",
            measure: measure_f64::<N, false>,
        },
        Case {
            size: N,
            precision: "f64",
            direction: "inverse",
            measure: measure_f64::<N, true>,
        },
    ]
}

#[inline(never)]
fn measure_f32<const N: usize, const INVERSE: bool>(iterations: u64) -> Duration {
    let input: [Complex<f32>; N] =
        std::array::from_fn(|i| Complex::new(i as f32 * 0.1 + 0.25, -(i as f32 * 0.05 + 0.1)));
    let start = Instant::now();
    for _ in 0..iterations {
        let output = if INVERSE {
            ifft::<N, _, _>(black_box(input))
        } else {
            fft::<N, _, _>(black_box(input))
        };
        black_box(output);
    }
    start.elapsed()
}

#[inline(never)]
fn measure_f64<const N: usize, const INVERSE: bool>(iterations: u64) -> Duration {
    let input: [Complex<f64>; N] =
        std::array::from_fn(|i| Complex::new(i as f64 * 0.1 + 0.25, -(i as f64 * 0.05 + 0.1)));
    let start = Instant::now();
    for _ in 0..iterations {
        let output = if INVERSE {
            ifft::<N, _, _>(black_box(input))
        } else {
            fft::<N, _, _>(black_box(input))
        };
        black_box(output);
    }
    start.elapsed()
}

fn calibrated_iterations(case: Case, budget: Duration) -> u64 {
    let target_ns = budget.as_nanos();
    let mut iterations = 1u64;
    loop {
        let elapsed_ns = (case.measure)(iterations).as_nanos().max(1);
        if elapsed_ns >= target_ns {
            return iterations;
        }
        let multiplier = (target_ns / elapsed_ns).clamp(2, 32) as u64;
        iterations = iterations.saturating_mul(multiplier);
        if iterations == u64::MAX {
            return iterations;
        }
    }
}

pub fn main(groups: &[[Case; 4]]) {
    let mut args = std::env::args().skip(1);
    let sizes = args.next().expect("expected comma-separated sizes");
    let budget_ms: u64 = args
        .next()
        .expect("expected budget in milliseconds")
        .parse()
        .expect("invalid budget");
    let rounds: usize = args
        .next()
        .expect("expected round count")
        .parse()
        .expect("invalid round count");
    assert!(budget_ms > 0 && rounds > 0);
    assert!(args.next().is_none(), "unexpected argument");

    let selected: std::collections::HashSet<usize> = sizes
        .split(',')
        .map(|part| part.parse().expect("invalid size"))
        .collect();
    let budget = Duration::from_millis(budget_ms);

    // A newly launched process can begin at a lower CPU frequency. Warm up
    // before reporting any case so a fresh build is comparable to a rerun.
    let warmup_case = groups
        .iter()
        .find(|group| selected.contains(&group[0].size))
        .expect("no selected sizes in this shard")[0];
    let warmup_start = Instant::now();
    while warmup_start.elapsed() < Duration::from_millis(500) {
        (warmup_case.measure)(1000);
    }

    println!("size,precision,direction,ns_per_transform");
    for group in groups {
        if !selected.contains(&group[0].size) {
            continue;
        }
        for case in group {
            let iterations = calibrated_iterations(*case, budget);
            let mut samples = Vec::with_capacity(rounds);
            for _ in 0..rounds {
                let elapsed_ns = (case.measure)(iterations).as_nanos() as f64;
                samples.push(elapsed_ns / iterations as f64);
            }
            samples.sort_by(f64::total_cmp);
            let middle = rounds / 2;
            let median = if rounds.is_multiple_of(2) {
                (samples[middle - 1] + samples[middle]) / 2.0
            } else {
                samples[middle]
            };
            println!(
                "{},{},{},{:.6}",
                case.size, case.precision, case.direction, median
            );
        }
    }
}
