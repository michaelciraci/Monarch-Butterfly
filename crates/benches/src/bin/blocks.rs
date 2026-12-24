//! Time the parts of a two-pass transform. See crates/benches/README.md.
//!
//! `block` runs W independent transforms, one per SIMD lane. `first` is the
//! first pass alone, `second` the second and `both` the complete transform.
//! RustFFT computes the same transforms for `block` and the complete length
//! for the others. Set FFT_PART to run a single part.
use monarch_butterfly::{Batch, FftScalar, SimdBackend};
use num_complex::Complex;
use rustfft::{FftDirection, FftNum, FftPlanner};
use std::{
    hint::black_box,
    time::{Duration, Instant},
};

type Run<T> = Box<dyn Fn(&[Complex<T>], &mut [Complex<T>])>;
struct Case<T> {
    part: &'static str,
    a: usize,
    b: usize,
    len: usize,
    fft: usize,
    run: Run<T>,
}

macro_rules! catalogue {
    ($name:ident, $t:ty) => {
        fn $name<const INV: bool>() -> Vec<Case<$t>> {
            const W: usize = <<$t as FftScalar>::Simd as SimdBackend<$t>>::LANES;
            let mut cases: Vec<Case<$t>> = Vec::new();
            macro_rules! block {
                ($d:literal) => {
                    cases.push(Case {
                        part: "block",
                        a: $d,
                        b: 1,
                        len: $d * W,
                        fft: $d,
                        run: Box::new(|x, y| {
                            let y: &mut [[Complex<$t>; W]; $d] =
                                y.as_chunks_mut::<W>().0.try_into().unwrap();
                            let x: &[[Complex<$t>; W]; $d] =
                                x.as_chunks::<W>().0.try_into().unwrap();
                            <$t>::batch::<$d, INV>(x, y);
                        }),
                    })
                };
            }
            macro_rules! passes {
                ($a:literal, $b:literal) => {
                    for (part, run) in [
                        (
                            "first",
                            <$t>::first::<{ $a * $b }, $a, $b, INV> as fn(&[_], &mut [_]),
                        ),
                        ("second", |_, y| <$t>::second::<{ $a * $b }, $a, $b, INV>(y)),
                        ("both", <$t>::layout::<{ $a * $b }, $a, $b, INV>),
                    ] {
                        cases.push(Case {
                            part,
                            a: $a,
                            b: $b,
                            len: $a * $b,
                            fft: $a * $b,
                            run: Box::new(run),
                        });
                    }
                };
            }
            block!(8);
            block!(15);
            block!(16);
            block!(32);
            block!(45);
            block!(48);
            block!(64);
            block!(128);
            passes!(16, 16);
            passes!(32, 15);
            passes!(16, 32);
            passes!(32, 16);
            passes!(64, 15);
            passes!(32, 32);
            passes!(16, 64);
            passes!(64, 16);
            passes!(32, 45);
            passes!(45, 32);
            passes!(32, 48);
            passes!(48, 32);
            passes!(32, 64);
            passes!(64, 32);
            passes!(64, 64);
            passes!(64, 128);
            passes!(128, 64);
            passes!(128, 128);
            cases
        }
    };
}
catalogue!(single, f32);
catalogue!(double, f64);

fn measure(mut run: impl FnMut()) -> f64 {
    let mut count = 1;
    loop {
        let start = Instant::now();
        for _ in 0..count {
            run();
        }
        let elapsed = start.elapsed();
        if elapsed >= Duration::from_millis(2) {
            return elapsed.as_secs_f64() * 1e9 / count as f64;
        }
        count *= 2;
    }
}

fn study<T: FftNum>(cases: Vec<Case<T>>, direction: FftDirection, trials: usize) {
    let precision = std::any::type_name::<T>();
    let mut planner = FftPlanner::<T>::new();
    let zero = Complex::new(T::zero(), T::zero());
    let mut seed = 123u32;
    let mut sample = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        T::from_f64(seed as f64 / 2147483648. - 1.).unwrap()
    };
    let only = std::env::var("FFT_PART").unwrap_or_default();
    for trial in 0..trials {
        for case in cases.iter().filter(|c| c.part.contains(&only)) {
            let plan = planner.plan_fft(case.fft, direction);
            let mut scratch = vec![zero; plan.get_immutable_scratch_len()];
            let x: Vec<_> = (0..case.len)
                .map(|_| Complex::new(sample(), sample()))
                .collect();
            let mut y = vec![zero; case.len];
            let mut times = [0.0; 2];
            for i in [trial % 2, 1 - trial % 2] {
                times[i] = measure(|| {
                    if i == 0 {
                        (case.run)(black_box(&x), black_box(&mut y));
                    } else {
                        plan.process_immutable_with_scratch(
                            black_box(&x),
                            black_box(&mut y),
                            &mut scratch,
                        );
                    }
                    black_box(&y);
                });
            }
            println!(
                "{},{precision},{direction:?},{},{},{},{:.3},{:.3}",
                case.part,
                case.a,
                case.b,
                trial + 1,
                times[0],
                times[1]
            );
        }
    }
}

fn main() {
    let trials = match std::env::var("FFT_TRIALS") {
        Ok(s) => s.parse::<usize>().expect("invalid trial count"),
        Err(_) => 12,
    };
    assert!(trials.is_multiple_of(2), "use an even number of trials");
    println!("part,precision,direction,first,second,trial,monarch_ns,rustfft_ns");
    study(single::<false>(), FftDirection::Forward, trials);
    study(single::<true>(), FftDirection::Inverse, trials);
    study(double::<false>(), FftDirection::Forward, trials);
    study(double::<true>(), FftDirection::Inverse, trials);
}
