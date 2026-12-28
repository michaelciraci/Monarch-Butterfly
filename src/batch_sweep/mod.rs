//! Run with scripts/batch-sweep.sh. These kernels are never selected by the public API.
extern crate std;
mod kernels;

use crate::{Complex, FftScalar, Vector};
use core::hint::black_box;
use kernels::{current, full, hybrid};
use rustfft::{FftNum, FftPlanner};
use std::{env, time::Instant, vec, vec::Vec};

type Run<T> = fn(&[Complex<T>], &mut [Complex<T>]);
type Plan<T> = (&'static str, usize, Run<T>);

// Independent scalar reference for sample-major groups. Incomplete groups
// retain the public layout and always use the production tail.
fn arrange<T: Copy>(data: &[T], n: usize, b: usize) -> Vec<T> {
    let mut out = data.to_vec();
    for (src, dst) in data.chunks_exact(n * b).zip(out.chunks_exact_mut(n * b)) {
        for j in 0..b {
            for i in 0..n {
                dst[i * b + j] = src[j * n + i];
            }
        }
    }
    out
}

fn measure<T>(run: Run<T>, x: &[Complex<T>], y: &mut [Complex<T>], iterations: usize) -> u128 {
    let start = Instant::now();
    for _ in 0..iterations {
        run(black_box(x), black_box(&mut *y));
        black_box(&*y);
    }
    start.elapsed().as_nanos()
}

fn compare<T: FftScalar + FftNum, const N: usize, const INV: bool>(
    plans: &[Plan<T>],
    trials: usize,
    us: u128,
) {
    let precision = core::any::type_name::<T>();
    let direction = if INV { "inverse" } else { "forward" };
    let mut planner = FftPlanner::<T>::new();
    let reference = if INV {
        planner.plan_fft_inverse(N)
    } else {
        planner.plan_fft_forward(N)
    };
    let mut state = 17_u32;
    let mut sample = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        T::from_f64(state as f64 / 2147483648. - 1.).unwrap()
    };
    let data: Vec<_> = (0..1024 * N)
        .map(|_| Complex::new(sample(), sample()))
        .collect();
    for batch in [1, 2, 3, 4, 7, 8, 15, 16, 32, 33, 64, 256, 1024] {
        let input = &data[..batch * N];
        let mut expected = input.to_vec();
        reference.process(&mut expected);
        let mut output = vec![Complex::new(T::zero(), T::zero()); input.len()];
        let mut cases = Vec::new();
        for &(name, b, run) in plans {
            if batch < b {
                continue;
            }
            let packed = name == "packed";
            let x = packed.then(|| arrange(input, N, b));
            let want = packed.then(|| arrange(&expected, N, b));
            let xref = x.as_deref().unwrap_or(input);
            output.fill(Complex::new(T::nan(), T::nan()));
            run(xref, &mut output);
            let expected_layout = want.as_deref().unwrap_or(&expected);
            for (got, want) in output.chunks(N * b).zip(expected_layout.chunks(N * b)) {
                let mut err = 0.;
                let mut norm = 0.;
                for (&v, &w) in got.iter().zip(want) {
                    err += (v - w).norm_sqr().to_f64().unwrap();
                    norm += w.norm_sqr().to_f64().unwrap();
                }
                let limit = if size_of::<T>() == 4 { 1e-12 } else { 1e-28 };
                assert!(
                    err < limit * norm,
                    "{precision} {direction} N={N} batch={batch} {name} x{b} error={err} norm={norm}"
                );
            }
            let mut it = 1;
            while measure(run, xref, &mut output, it) < us * 1000 {
                it *= 2;
            }
            cases.push((name, b, run, x, it));
        }
        for trial in 0..trials {
            cases.rotate_left(1);
            for &(name, b, run, ref x, it) in &cases {
                let ns = measure(run, x.as_deref().unwrap_or(input), &mut output, it) as f64
                    / (it * batch) as f64;
                std::println!(
                    "batch,{N},{precision},{direction},{batch},{name},{b},{trial},{ns:.6}"
                );
            }
        }
    }
}

macro_rules! length {
    ($ty:ty,$inv:ident,$n:literal,$h:literal,$c:literal,$trials:ident,$us:ident) => {{
        const L: usize = <<$ty as crate::scalar::Arithmetic>::Simd as Vector<$ty>>::LANES / 2;
        let mut plans: Vec<Plan<$ty>> = vec![("current", 1, current::<$ty, $n, $inv>)];
        macro_rules! across {
            ($b:expr) => {{
                plans.push((
                    "across",
                    $b,
                    full::<$ty, $n, $inv, $h, $c, L, { $b }, false, false>,
                ));
                plans.push((
                    "direct",
                    $b,
                    full::<$ty, $n, $inv, $h, $c, L, { $b }, false, true>,
                ));
                plans.push((
                    "packed",
                    $b,
                    full::<$ty, $n, $inv, $h, $c, L, { $b }, true, false>,
                ));
            }};
        }
        macro_rules! share {
            ($w:literal) => {
                let run: Option<Run<$ty>> = const {
                    if L > $w {
                        Some(
                            hybrid::<
                                $ty,
                                $n,
                                $inv,
                                $h,
                                $c,
                                L,
                                { L / $w },
                                $w,
                                { ($c as usize).div_ceil($w) },
                                { ($h as usize).div_ceil($w) },
                            >,
                        )
                    } else {
                        None
                    }
                };
                if let Some(run) = run {
                    plans.push(("hybrid", L / $w, run));
                }
            };
        }
        if L == 8 {
            share!(4);
        }
        if L >= 4 {
            share!(2);
        }
        if L >= 2 {
            across!(L);
        }
        if L <= 4 {
            across!(2 * L);
        }
        compare::<$ty, $n, $inv>(&plans, $trials, $us);
    }};
}

fn sweep<const INV: bool>(trials: usize, us: u128) {
    macro_rules! sizes {
        ($t:ty) => {{
            length!($t, INV, 8, 4, 2, trials, us);
            length!($t, INV, 16, 4, 4, trials, us);
            length!($t, INV, 32, 4, 8, trials, us);
            length!($t, INV, 48, 4, 12, trials, us);
            length!($t, INV, 64, 8, 8, trials, us);
            length!($t, INV, 80, 4, 20, trials, us);
            length!($t, INV, 100, 10, 10, trials, us);
            length!($t, INV, 128, 8, 16, trials, us);
        }};
    }
    sizes!(f32);
    sizes!(f64);
}

#[test]
#[ignore = "manual batch timing experiment"]
fn measure_batch_sweep() {
    let trials = env::var("TRIALS").map_or(5, |s| s.parse().unwrap());
    let us = env::var("SAMPLE_US").map_or(1000, |s| s.parse().unwrap());
    assert!(trials > 0 && us > 0);
    sweep::<false>(trials, us);
    sweep::<true>(trials, us);
}
