use criterion::{Criterion, black_box, criterion_group, criterion_main};
use monarch_butterfly::fft;
use num_complex::Complex;
use num_traits::{Float, NumCast};
use rustfft::FftPlanner;

fn sample_input<T: Float + NumCast, const N: usize>() -> [Complex<T>; N] {
    core::array::from_fn(|i| {
        let re_f32 = (i as f32) * 0.1 + 0.25;
        let im_f32 = -((i as f32) * 0.05 + 0.1);
        let re = <T as NumCast>::from(re_f32).unwrap_or_else(T::zero);
        let im = <T as NumCast>::from(im_f32).unwrap_or_else(T::zero);
        Complex::new(re, im)
    })
}

#[inline(never)]
fn monarch_16_f32(input: [Complex<f32>; 16]) -> [Complex<f32>; 16] {
    fft::<16, _, _>(input)
}

#[inline(never)]
fn monarch_16_f64(input: [Complex<f64>; 16]) -> [Complex<f64>; 16] {
    fft::<16, _, _>(input)
}

fn bench_16(c: &mut Criterion) {
    const N: usize = 16;

    // rustfft f32 (in-place)
    {
        let mut planner = FftPlanner::<f32>::new();
        let fft_plan = planner.plan_fft_forward(N);
        let base: [Complex<f32>; N] = sample_input();
        let mut scratch = vec![Complex::ZERO; fft_plan.get_inplace_scratch_len()];

        c.bench_function("rustfft-f32-16", |b| {
            b.iter(|| {
                let mut buf = black_box(base);
                fft_plan.process_with_scratch(black_box(&mut buf), black_box(&mut scratch));
                black_box(buf);
            })
        });
    }

    // monarch_butterfly f32 (returns [Complex<f32>; 16])
    {
        let input: [Complex<f32>; N] = sample_input();
        c.bench_function("monarch-f32-16", |b| {
            b.iter(|| {
                black_box(monarch_16_f32(black_box(input)));
            })
        });
    }

    // rustfft f64 (in-place)
    {
        let mut planner = FftPlanner::<f64>::new();
        let fft_plan = planner.plan_fft_forward(N);
        let base: [Complex<f64>; N] = sample_input();
        let mut scratch = vec![Complex::ZERO; fft_plan.get_inplace_scratch_len()];

        c.bench_function("rustfft-f64-16", |b| {
            b.iter(|| {
                let mut buf = black_box(base);
                fft_plan.process_with_scratch(black_box(&mut buf), black_box(&mut scratch));
                black_box(buf);
            })
        });
    }

    // monarch_butterfly f64 (returns [Complex<f64>; 16])
    {
        let input: [Complex<f64>; N] = sample_input();
        c.bench_function("monarch-f64-16", |b| {
            b.iter(|| {
                black_box(monarch_16_f64(black_box(input)));
            })
        });
    }
}

criterion_group!(benches, bench_16);
criterion_main!(benches);