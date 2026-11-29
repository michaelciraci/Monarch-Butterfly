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

fn bench_size<const N: usize>(c: &mut Criterion) {
    // rustfft f32 (in-place)
    {
        let mut planner = FftPlanner::<f32>::new();
        let fft_plan = planner.plan_fft_forward(N);
        let base: [Complex<f32>; N] = sample_input();
        let mut scratch = vec![Complex::ZERO; fft_plan.get_inplace_scratch_len()];

        c.bench_function(&format!("rustfft-f32-{N}"), |b| {
            b.iter(|| {
                let mut buf = black_box(base);
                fft_plan.process_with_scratch(black_box(&mut buf), black_box(&mut scratch));
                black_box(buf);
            })
        });
    }

    // monarch_butterfly f32
    {
        let input: [Complex<f32>; N] = sample_input();
        c.bench_function(&format!("monarch-f32-{N}"), |b| {
            b.iter(|| {
                black_box(fft::<N, _, _>(black_box(input)));
            })
        });
    }

    // rustfft f64 (in-place)
    {
        let mut planner = FftPlanner::<f64>::new();
        let fft_plan = planner.plan_fft_forward(N);
        let base: [Complex<f64>; N] = sample_input();
        let mut scratch = vec![Complex::ZERO; fft_plan.get_inplace_scratch_len()];

        c.bench_function(&format!("rustfft-f64-{N}"), |b| {
            b.iter(|| {
                let mut buf = black_box(base);
                fft_plan.process_with_scratch(black_box(&mut buf), black_box(&mut scratch));
                black_box(buf);
            })
        });
    }

    // monarch_butterfly f64
    {
        let input: [Complex<f64>; N] = sample_input();
        c.bench_function(&format!("monarch-f64-{N}"), |b| {
            b.iter(|| {
                black_box(fft::<N, _, _>(black_box(input)));
            })
        });
    }
}

fn bench_comparisons(c: &mut Criterion) {
    bench_size::<1>(c);
    bench_size::<2>(c);
    bench_size::<3>(c);
    bench_size::<4>(c);
    bench_size::<5>(c);
    bench_size::<6>(c);
    bench_size::<7>(c);
    bench_size::<8>(c);
    bench_size::<9>(c);
    bench_size::<10>(c);
    bench_size::<11>(c);
    bench_size::<12>(c);
    bench_size::<13>(c);
    bench_size::<14>(c);
    bench_size::<15>(c);
    bench_size::<16>(c);
}

criterion_group!(benches, bench_comparisons);
criterion_main!(benches);
