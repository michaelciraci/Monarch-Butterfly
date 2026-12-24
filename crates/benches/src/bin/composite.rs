//! Output-reusing composite FFT experiment. See crates/benches/README.md.
#[path = "composite/kernel.rs"]
mod kernel;

use kernel::transform;
use num_complex::Complex;
use rustfft::{FftDirection, FftNum, FftPlanner};
use std::{
    hint::black_box,
    time::{Duration, Instant},
};

type Kernel<T> = fn(&[Complex<T>], &mut [Complex<T>]);
struct Case<T> {
    size: usize,
    rows: usize,
    algorithm: &'static str,
    run: Kernel<T>,
}

const fn coprime(mut a: usize, mut b: usize) -> bool {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a == 1
}

// Keep dimensions literal at the call site so stable Rust can instantiate
// only the requested leaves. Do not instantiate Good-Thomas for shared factors.
macro_rules! shape {
    ($cases:ident,$t:ty,$inv:ident,$a:literal,$b:literal) => {{
        let mut add = |algorithm, run: Kernel<$t>| {
            $cases.push(Case {
                size: $a * $b,
                rows: $b,
                algorithm,
                run,
            })
        };
        macro_rules! both {
            ($kind:literal,$ct:expr,$gt:expr) => {{
                add(concat!($kind, "cooley-tukey"), $ct);
                let gt: Option<Kernel<$t>> = const {
                    if coprime($a, $b) {
                        Some($gt as Kernel<$t>)
                    } else {
                        None
                    }
                };
                if let Some(run) = gt {
                    add(concat!($kind, "good-thomas"), run);
                }
            }};
        }
        both!(
            "",
            transform::<$t, { $a * $b }, $a, $b, $inv, false>,
            transform::<$t, { $a * $b }, $a, $b, $inv, true>
        );
        {
            use monarch_butterfly::{FftScalar, SimdBackend};
            const W: usize = <<$t as FftScalar>::Simd as SimdBackend<$t>>::LANES;
            both!(
                "blocked-",
                kernel::blocked::<$t, { $a * $b }, $a, $b, $inv, false>,
                kernel::blocked::<$t, { $a * $b }, $a, $b, $inv, true>
            );
            both!(
                "batch-",
                kernel::batched::<$t, W, { $a * $b }, $a, $b, $inv, false>,
                kernel::batched::<$t, W, { $a * $b }, $a, $b, $inv, true>
            );
        }
    }};
}

macro_rules! catalogue {
    ($name:ident,$t:ty) => {
        fn $name<const INV: bool>() -> Vec<Case<$t>> {
            let mut cases = Vec::new();
            macro_rules! pair {
                ($a:literal,$b:literal) => {{
                    shape!(cases, $t, INV, $a, $b);
                    shape!(cases, $t, INV, $b, $a);
                }};
            }
            pair!(3, 67); // 201
            pair!(9, 27);
            shape!(cases, $t, INV, 16, 16);
            pair!(8, 32);
            pair!(15, 24);
            pair!(8, 45);
            shape!(cases, $t, INV, 21, 21);
            pair!(15, 32);
            pair!(16, 32);
            pair!(15, 37);
            shape!(cases, $t, INV, 27, 27);
            pair!(15, 64);
            pair!(8, 125);
            pair!(25, 40);
            pair!(16, 64);
            shape!(cases, $t, INV, 32, 32);
            pair!(32, 45);
            pair!(32, 48);
            pair!(32, 64);
            pair!(40, 63);
            pair!(25, 125);
            pair!(32, 128);
            shape!(cases, $t, INV, 64, 64);
            pair!(63, 80);
            pair!(55, 101);
            pair!(64, 128);
            shape!(cases, $t, INV, 100, 100);
            pair!(80, 125);
            pair!(125, 128);
            shape!(cases, $t, INV, 128, 128);
            {
                use monarch_butterfly::Batch;
                macro_rules! controls {
                    ($h:literal,$c:literal) => {{
                        cases.push(Case {
                            size: $h * $c,
                            rows: $c,
                            algorithm: "block8",
                            run: <$t>::power::<{ $h * $c }, $h, $c, INV>,
                        });
                        cases.push(Case {
                            size: $h * $c,
                            rows: $h * $c / 8,
                            algorithm: "thin8",
                            run: <$t>::power::<{ $h * $c }, 8, { $h * $c / 8 }, INV>,
                        });
                    }};
                }
                // Same decomposition and leaves as batch, with contiguous
                // twiddles and split values between passes.
                macro_rules! layout {
                    ($a:literal,$b:literal) => {{
                        cases.push(Case {
                            size: $a * $b,
                            rows: $b,
                            algorithm: "simd-cooley-tukey",
                            run: <$t>::layout::<{ $a * $b }, $a, $b, INV>,
                        });
                    }};
                }
                layout!(15, 32);
                layout!(32, 15);
                layout!(15, 64);
                layout!(64, 15);
                layout!(32, 45);
                layout!(45, 32);
                layout!(32, 48);
                layout!(48, 32);
                layout!(16, 16);
                layout!(8, 32);
                layout!(32, 8);
                layout!(16, 32);
                layout!(32, 16);
                layout!(16, 64);
                layout!(64, 16);
                layout!(32, 32);
                layout!(32, 64);
                layout!(64, 32);
                layout!(32, 128);
                layout!(128, 32);
                layout!(64, 64);
                layout!(64, 128);
                layout!(128, 64);
                layout!(128, 128);
                controls!(16, 16);
                controls!(32, 16);
                controls!(32, 32);
                controls!(64, 32);
                controls!(64, 64);
                controls!(128, 64);
                controls!(128, 128);
                cases.sort_by_key(|case| case.size);
            }
            cases
        }
    };
}
catalogue!(single, f32);
catalogue!(double, f64);

fn measure<T: Copy>(
    x: &[Complex<T>],
    y: &mut [Complex<T>],
    mut run: impl FnMut(&[Complex<T>], &mut [Complex<T>]),
) -> f64 {
    let mut count = 1;
    loop {
        let start = Instant::now();
        for _ in 0..count {
            run(black_box(x), black_box(&mut *y));
            black_box(&*y);
        }
        let elapsed = start.elapsed();
        if elapsed >= Duration::from_millis(3) {
            return elapsed.as_secs_f64() * 1e9 / count as f64;
        }
        count *= 2;
    }
}

fn study<T: FftNum + rustfft::num_traits::ToPrimitive>(
    cases: Vec<Case<T>>,
    direction: FftDirection,
    trials: usize,
    filter: fn(&str) -> bool,
) {
    let precision = std::any::type_name::<T>();
    let mut planner = FftPlanner::<T>::new();
    let cast = |v: f64| T::from_f64(v).unwrap();
    let zero = Complex::new(T::zero(), T::zero());
    let poison = Complex::new(cast(f64::NAN), cast(f64::NAN));
    let mut cases = cases;
    cases.retain(|case| filter(case.algorithm));
    for group in cases.chunk_by(|a, b| a.size == b.size) {
        let n = group[0].size;
        let plan = planner.plan_fft(n, direction);
        let mut scratch = vec![zero; plan.get_immutable_scratch_len()];
        let mut y = vec![poison; n];
        let mut expected = vec![zero; n];
        let mut seed = 123u32;
        let mut sample = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            cast(seed as f64 / 2147483648. - 1.)
        };
        let input: Vec<_> = (0..n).map(|_| Complex::new(sample(), sample())).collect();
        let mut impulse = vec![zero; n];
        impulse[n - 1].re = T::one();
        for x in [&impulse, &input] {
            let before = x.clone();
            plan.process_immutable_with_scratch(x, &mut expected, &mut scratch);
            for case in group {
                y.fill(poison);
                (case.run)(x, &mut y);
                assert_eq!(*x, before);
                let norm = |z: Complex<T>| z.norm_sqr().to_f64().unwrap();
                let error = (y
                    .iter()
                    .zip(&expected)
                    .map(|(&v, &w)| norm(v - w))
                    .sum::<f64>()
                    / expected.iter().copied().map(norm).sum::<f64>())
                .sqrt();
                assert!(
                    error < if size_of::<T>() == 4 { 1e-5 } else { 1e-12 },
                    "{n} {precision} {direction:?} {} rows={} relative L2 {error}",
                    case.algorithm,
                    case.rows
                );
            }
        }
        for trial in 0..trials {
            for i in 0..group.len() {
                let case = &group[(i + trial) % group.len()];
                let mut reference = |x: &[Complex<T>], y: &mut [Complex<T>]| {
                    plan.process_immutable_with_scratch(x, y, &mut scratch)
                };
                let (monarch, rustfft) = if trial % 2 == 0 {
                    (
                        measure(&input, &mut y, case.run),
                        measure(&input, &mut y, &mut reference),
                    )
                } else {
                    let rustfft = measure(&input, &mut y, &mut reference);
                    (measure(&input, &mut y, case.run), rustfft)
                };
                println!(
                    "{n},{precision},{direction:?},{},{},{},{},{monarch:.3},{rustfft:.3}",
                    case.algorithm,
                    n / case.rows,
                    case.rows,
                    trial + 1
                );
            }
        }
    }
}

fn suite(trials: usize, filter: fn(&str) -> bool) {
    study(single::<false>(), FftDirection::Forward, trials, filter);
    study(single::<true>(), FftDirection::Inverse, trials, filter);
    study(double::<false>(), FftDirection::Forward, trials, filter);
    study(double::<true>(), FftDirection::Inverse, trials, filter);
}

fn main() {
    let trials = match std::env::var("FFT_TRIALS") {
        Ok(s) => s.parse::<usize>().expect("invalid trial count"),
        Err(_) => 12,
    };
    assert!(trials.is_multiple_of(2), "use an even number of trials");
    println!("size,precision,direction,algorithm,first,second,trial,monarch_ns,rustfft_ns");
    suite(trials, |_| true);
}

#[test]
fn output_reuse_on_small_stack() {
    std::thread::Builder::new()
        .stack_size(256 * 1024)
        .spawn(|| suite(0, |a| !matches!(a, "thin8" | "block8")))
        .unwrap()
        .join()
        .unwrap();
}

#[test]
fn power_controls() {
    suite(0, |a| matches!(a, "thin8" | "block8"));
}
