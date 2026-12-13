#[path = "scan_api.rs"]
pub mod api;
#[cfg(feature = "reusable-buffers")]
#[path = "buffers.rs"]
mod buffers;
use num_complex::Complex;
#[cfg(not(feature = "planner-audit-verify-only"))]
use std::hint::black_box;
use std::time::{Duration, Instant};

#[derive(Clone, Copy)]
pub struct Case {
    size: usize,
    precision: &'static str,
    direction: &'static str,
    measure: fn(u64) -> Duration,
    #[cfg(feature = "planner-audit-verify")]
    verify: fn(),
    #[cfg(feature = "reusable-buffers")]
    paired: fn(Duration, usize, usize) -> [f64; 2],
}

pub fn cases<const N: usize>() -> [Case; 4] {
    [
        Case {
            size: N,
            precision: "f32",
            direction: "forward",
            #[cfg(not(feature = "planner-audit-verify-only"))]
            measure: measure_f32::<N, false>,
            #[cfg(feature = "planner-audit-verify-only")]
            measure: unused_measure,
            #[cfg(feature = "planner-audit-verify")]
            verify: verify_f32::<N, false>,
            #[cfg(feature = "reusable-buffers")]
            paired: paired::<f32, N, false>,
        },
        Case {
            size: N,
            precision: "f32",
            direction: "inverse",
            #[cfg(not(feature = "planner-audit-verify-only"))]
            measure: measure_f32::<N, true>,
            #[cfg(feature = "planner-audit-verify-only")]
            measure: unused_measure,
            #[cfg(feature = "planner-audit-verify")]
            verify: verify_f32::<N, true>,
            #[cfg(feature = "reusable-buffers")]
            paired: paired::<f32, N, true>,
        },
        Case {
            size: N,
            precision: "f64",
            direction: "forward",
            #[cfg(not(feature = "planner-audit-verify-only"))]
            measure: measure_f64::<N, false>,
            #[cfg(feature = "planner-audit-verify-only")]
            measure: unused_measure,
            #[cfg(feature = "planner-audit-verify")]
            verify: verify_f64::<N, false>,
            #[cfg(feature = "reusable-buffers")]
            paired: paired::<f64, N, false>,
        },
        Case {
            size: N,
            precision: "f64",
            direction: "inverse",
            #[cfg(not(feature = "planner-audit-verify-only"))]
            measure: measure_f64::<N, true>,
            #[cfg(feature = "planner-audit-verify-only")]
            measure: unused_measure,
            #[cfg(feature = "planner-audit-verify")]
            verify: verify_f64::<N, true>,
            #[cfg(feature = "reusable-buffers")]
            paired: paired::<f64, N, true>,
        },
    ]
}

#[cfg(feature = "planner-audit-verify-only")]
fn unused_measure(_: u64) -> Duration {
    panic!("verification-only build cannot measure performance")
}

#[cfg(feature = "planner-audit-verify")]
macro_rules! verifier {
    ($name:ident, $scalar:ty, $tolerance:expr) => {
        fn $name<const N: usize, const INVERSE: bool>() {
            let input: [Complex<$scalar>; N] = std::array::from_fn(|i| {
                Complex::new((i * 17 % 97) as $scalar / 37.0, (i * i % 89) as $scalar / 31.0)
            });
            let actual = api::by_value::<N, INVERSE, _>(input);
            let mut expected = input.to_vec();
            let mut planner = rustfft::FftPlanner::<$scalar>::new();
            let fft = if INVERSE { planner.plan_fft_inverse(N) } else { planner.plan_fft_forward(N) };
            fft.process(&mut expected);
            for (index, (got, want)) in actual.iter().zip(expected.iter()).enumerate() {
                for (component, observed, expected) in [("real", got.re, want.re), ("imaginary", got.im, want.im)] {
                    assert!(
                        (observed - expected).abs() <= $tolerance * (1.0 + expected.abs()),
                        "size {N} inverse {INVERSE} index {index} {component}: {observed} != {expected}"
                    );
                }
            }
        }
    };
}

#[cfg(feature = "planner-audit-verify")]
verifier!(verify_f32, f32, 0.001);
#[cfg(feature = "planner-audit-verify")]
verifier!(verify_f64, f64, 1e-8);

#[inline(never)]
#[cfg(not(feature = "planner-audit-verify-only"))]
pub(super) fn measure_f32<const N: usize, const INVERSE: bool>(iterations: u64) -> Duration {
    let input: [Complex<f32>; N] =
        std::array::from_fn(|i| Complex::new(i as f32 * 0.1 + 0.25, -(i as f32 * 0.05 + 0.1)));
    let start = Instant::now();
    for _ in 0..iterations {
        let output = api::by_value::<N, INVERSE, _>(black_box(input));
        black_box(output);
    }
    start.elapsed()
}

#[inline(never)]
#[cfg(not(feature = "planner-audit-verify-only"))]
pub(super) fn measure_f64<const N: usize, const INVERSE: bool>(iterations: u64) -> Duration {
    let input: [Complex<f64>; N] =
        std::array::from_fn(|i| Complex::new(i as f64 * 0.1 + 0.25, -(i as f64 * 0.05 + 0.1)));
    let start = Instant::now();
    for _ in 0..iterations {
        let output = api::by_value::<N, INVERSE, _>(black_box(input));
        black_box(output);
    }
    start.elapsed()
}

fn median_ns(budget: Duration, rounds: usize, mut measure: impl FnMut(u64) -> Duration) -> f64 {
    let target_ns = budget.as_nanos();
    let mut iterations = 1u64;
    loop {
        let elapsed_ns = measure(iterations).as_nanos().max(1);
        if elapsed_ns >= target_ns {
            break;
        }
        let multiplier = (target_ns / elapsed_ns).clamp(2, 32) as u64;
        iterations = iterations.saturating_mul(multiplier);
        if iterations == u64::MAX {
            break;
        }
    }
    let mut samples = Vec::with_capacity(rounds);
    for _ in 0..rounds {
        samples.push(measure(iterations).as_nanos() as f64 / iterations as f64);
    }
    samples.sort_by(f64::total_cmp);
    let middle = rounds / 2;
    if rounds.is_multiple_of(2) {
        (samples[middle - 1] + samples[middle]) / 2.0
    } else {
        samples[middle]
    }
}

#[cfg(feature = "reusable-buffers")]
fn paired<
    T: monarch_butterfly::FftRoots<N> + rustfft::FftNum,
    const N: usize,
    const INVERSE: bool,
>(
    budget: Duration,
    rounds: usize,
    trial: usize,
) -> [f64; 2] {
    let mut times = [0.0; 2];
    buffers::compare::<T, N, INVERSE>(trial, false, |mode, _, _, run| {
        let index = match mode {
            "borrowed" => 0,
            "rustfft" => 1,
            _ => unreachable!(),
        };
        times[index] = median_ns(budget, rounds, run);
    });
    times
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
    #[cfg(feature = "reusable-buffers")]
    let mut reusable = None;
    #[cfg(feature = "planner-audit-verify")]
    let verify = match args.next() {
        #[cfg(feature = "reusable-buffers")]
        Some(value) if value == "--reusable" => {
            reusable = Some(
                args.next()
                    .expect("trial")
                    .parse::<usize>()
                    .expect("invalid trial"),
            );
            false
        }
        None => false,
        Some(value) if value == "--verify" => true,
        Some(_) => panic!("unexpected argument"),
    };
    assert!(args.next().is_none(), "unexpected argument");

    let selected: std::collections::HashSet<usize> = sizes
        .split(',')
        .map(|part| part.parse().expect("invalid size"))
        .collect();
    let budget = Duration::from_millis(budget_ms);

    #[cfg(feature = "planner-audit-verify")]
    if verify {
        let mut checked = 0;
        for group in groups {
            if selected.contains(&group[0].size) {
                for case in group {
                    (case.verify)();
                    checked += 1;
                }
            }
        }
        assert_eq!(checked, selected.len() * 4, "missing requested audit cases");
        return;
    }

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

    let header = "size,precision,direction,ns_per_transform";
    #[cfg(feature = "reusable-buffers")]
    let header = if reusable.is_some() {
        "size,precision,direction,ns_per_transform,rustfft_ns"
    } else {
        header
    };
    println!("{header}");
    for group in groups {
        if !selected.contains(&group[0].size) {
            continue;
        }
        for case in group {
            #[cfg(feature = "reusable-buffers")]
            if let Some(trial) = reusable {
                let [monarch, rustfft] = (case.paired)(budget, rounds, trial);
                println!(
                    "{},{},{},{monarch:.6},{rustfft:.6}",
                    case.size, case.precision, case.direction
                );
                continue;
            }
            let median = median_ns(budget, rounds, case.measure);
            println!(
                "{},{},{},{:.6}",
                case.size, case.precision, case.direction, median
            );
        }
    }
}
