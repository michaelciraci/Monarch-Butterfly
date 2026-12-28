//! Compare short f32 plans inside one AVX-512F binary, without exposing
//! experimental kernels through the library API.
extern crate std;

use super::*;
use crate::simd::{CompactF32, F32};
use core::hint::black_box;
use std::time::Instant;

// Use the smallest full registers for the first pass. Join the transposed
// 2x2, 4x4 or 8x8 tiles into full eight-sample columns for the second.
#[inline(always)]
fn group<V: Vector<f32>, const N: usize, const INV: bool, const L: usize>(
    x: &[Complex<f32>; N],
    start: usize,
) -> [Interleaved<f32>; L] {
    let bins = inlined_butterfly::<_, N, INV, 8, _>(
        #[inline(always)]
        |r| Interleaved::<f32, V>::new(load::<f32, V, L>(&x[r * (N / 8) + start..])),
    );
    let mut cols = [[Complex::ZERO; 8]; L];
    unrolled::<(), 4>(
        #[inline(always)]
        |tile| {
            let base = tile * L;
            if base >= 8 {
                return;
            }
            let rows: [_; L] = unrolled(
                #[inline(always)]
                |i| {
                    let r = base + i;
                    if r == 0 {
                        bins[r].0
                    } else {
                        twiddle::<f32, V, N, INV, L>(bins[r], r, start).0
                    }
                },
            );
            let tile = V::transpose_samples(rows);
            for j in 0..L {
                store::<f32, V, L>(Interleaved::new(tile[j]), &mut cols[j][base..]);
            }
        },
    );
    cols.map(|col| Interleaved::new(load::<f32, F32, 8>(&col)))
}

fn mixed<const N: usize, const INV: bool, const C: usize>(
    input: &[Complex<f32>; N],
    output: &mut [Complex<f32>; N],
) {
    const {
        assert!(N == 8 * C && matches!(C, 4 | 6 | 10));
    }
    let mut columns = [Interleaved::<f32>::new(F32::splat(0.)); C];
    if C != 4 {
        columns[..2].copy_from_slice(&group::<<F32 as Vector<f32>>::Narrow, N, INV, 2>(input, 0));
    }
    if C == 10 {
        columns[2..].copy_from_slice(&group::<F32, N, INV, 8>(input, 2));
    } else {
        columns[C - 4..].copy_from_slice(&group::<CompactF32, N, INV, 4>(input, C - 4));
    }
    let bins = inlined_butterfly::<_, N, INV, C, _>(|j| columns[j]);
    unrolled::<(), C>(|j| store::<f32, F32, 8>(bins[j], &mut output[8 * j..]));
}

#[repr(align(64))]
struct Aligned<const N: usize>([Complex<f32>; N]);

fn compare<const N: usize, const INV: bool>(plans: &[(&str, Kernel<f32, N>)], trials: usize) {
    let input = Aligned(from_fn(|i| {
        Complex::new((i * 13 % 31) as f32 - 15., (i * i % 17) as f32 - 8.)
    }));
    let mut output = Aligned([Complex::ZERO; N]);
    let direction = if INV { "inverse" } else { "forward" };
    let mut expected = input.0;
    let mut planner = rustfft::FftPlanner::new();
    let reference = if INV {
        planner.plan_fft_inverse(N)
    } else {
        planner.plan_fft_forward(N)
    };
    reference.process(&mut expected);
    for &(name, run) in plans {
        output.0.fill(Complex::new(f32::NAN, f32::NAN));
        run(&input.0, &mut output.0);
        let error: f32 = output
            .0
            .iter()
            .zip(expected)
            .map(|(&a, b)| (a - b).norm_sqr())
            .sum();
        let energy: f32 = expected.iter().map(|x| x.norm_sqr()).sum();
        assert!(error < 1e-12 * energy, "{name} {N} {direction}");
    }

    // Rotate starting positions. Discard the first full round for warmup.
    if trials == 0 {
        return;
    }
    let iterations = (1 << 24) / N;
    for round in 0..=trials {
        for i in 0..plans.len() {
            let (name, run) = plans[(round + i) % plans.len()];
            let start = Instant::now();
            for _ in 0..iterations {
                run(black_box(&input.0), black_box(&mut output.0));
                black_box(&output.0);
            }
            let ns = start.elapsed().as_nanos() as f64 / iterations as f64;
            if round > 0 {
                std::println!("plan,{N},{direction},{name},{round},{ns:.6}");
            }
        }
    }
}

fn directions<const INV: bool>(trials: usize) {
    // apply parameters after the direction are height, columns, samples,
    // column groups and row tiles. Include the previous 16-point plan.
    compare::<16, INV>(
        &[
            ("256-4x4", apply::<f32, CompactF32, 16, INV, 4, 4, 4, 1, 1>),
            ("512-8x2", apply::<f32, F32, 16, INV, 8, 2, 8, 1, 1>),
        ],
        trials,
    );
    compare::<32, INV>(
        &[
            ("256-4x8", apply::<f32, CompactF32, 32, INV, 4, 8, 4, 2, 1>),
            ("512-8x4", apply::<f32, F32, 32, INV, 8, 4, 8, 1, 1>),
            ("mixed-8x4", mixed::<32, INV, 4>),
        ],
        trials,
    );
    compare::<48, INV>(
        &[
            (
                "256-4x12",
                apply::<f32, CompactF32, 48, INV, 4, 12, 4, 3, 1>,
            ),
            ("512-8x6", apply::<f32, F32, 48, INV, 8, 6, 8, 1, 1>),
            ("512-12x4", apply::<f32, F32, 48, INV, 12, 4, 8, 1, 2>),
            ("mixed-8x6", mixed::<48, INV, 6>),
        ],
        trials,
    );
    compare::<80, INV>(
        &[
            (
                "256-4x20",
                apply::<f32, CompactF32, 80, INV, 4, 20, 4, 5, 1>,
            ),
            ("512-8x10", apply::<f32, F32, 80, INV, 8, 10, 8, 2, 1>),
            ("512-10x8", apply::<f32, F32, 80, INV, 10, 8, 8, 1, 2>),
            ("mixed-8x10", mixed::<80, INV, 10>),
        ],
        trials,
    );
}

#[test]
fn validate_short_plans() {
    directions::<false>(0);
    directions::<true>(0);
}

#[test]
#[ignore = "timed by the AVX-512 workflow"]
fn measure_short_plans() {
    let trials = std::env::var("TRIALS").map_or(9, |s| s.parse().unwrap());
    directions::<false>(trials);
    directions::<true>(trials);
}
