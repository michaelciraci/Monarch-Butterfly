use criterion::{Criterion, black_box, criterion_group, criterion_main};
#[path = "../src/scan_api.rs"]
mod api;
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
                black_box(api::by_value::<N, false, _>(black_box(input)));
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
                black_box(api::by_value::<N, false, _>(black_box(input)));
            })
        });
    }
}

fn bench_comparisons(c: &mut Criterion) {
    // bench_size::<1>(c);
    // bench_size::<2>(c);
    // bench_size::<3>(c);
    // bench_size::<4>(c);
    // bench_size::<5>(c);
    // bench_size::<6>(c);
    // bench_size::<7>(c);
    // bench_size::<8>(c);
    // bench_size::<9>(c);
    // bench_size::<10>(c);
    // bench_size::<11>(c);
    bench_size::<12>(c);
    // bench_size::<13>(c);
    // bench_size::<14>(c);
    // bench_size::<15>(c);
    // bench_size::<16>(c);
    // bench_size::<17>(c);
    // bench_size::<18>(c);
    // bench_size::<19>(c);
    // bench_size::<20>(c);
    // bench_size::<21>(c);
    // bench_size::<22>(c);
    // bench_size::<23>(c);
    // bench_size::<24>(c);
    // bench_size::<25>(c);
    // bench_size::<26>(c);
    // bench_size::<27>(c);
    // bench_size::<28>(c);
    // bench_size::<29>(c);
    // bench_size::<30>(c);
    // bench_size::<31>(c);
    bench_size::<32>(c);
    // bench_size::<33>(c);
    // bench_size::<34>(c);
    // bench_size::<35>(c);
    bench_size::<36>(c);
    // bench_size::<37>(c);
    // bench_size::<38>(c);
    // bench_size::<39>(c);
    // bench_size::<40>(c);
    // bench_size::<41>(c);
    // bench_size::<42>(c);
    // bench_size::<43>(c);
    // bench_size::<44>(c);
    // bench_size::<45>(c);
    // bench_size::<46>(c);
    // bench_size::<47>(c);
    // bench_size::<48>(c);
    // bench_size::<49>(c);
    // bench_size::<50>(c);
    // bench_size::<51>(c);
    // bench_size::<52>(c);
    // bench_size::<53>(c);
    // bench_size::<54>(c);
    // bench_size::<55>(c);
    // bench_size::<56>(c);
    // bench_size::<57>(c);
    // bench_size::<58>(c);
    // bench_size::<59>(c);
    // bench_size::<60>(c);
    // bench_size::<61>(c);
    // bench_size::<62>(c);
    // bench_size::<63>(c);
    bench_size::<64>(c);
    // bench_size::<65>(c);
    // bench_size::<66>(c);
    // bench_size::<67>(c);
    // bench_size::<68>(c);
    // bench_size::<69>(c);
    // bench_size::<70>(c);
    // bench_size::<71>(c);
    bench_size::<72>(c);
    // bench_size::<73>(c);
    // bench_size::<74>(c);
    // bench_size::<75>(c);
    // bench_size::<76>(c);
    // bench_size::<77>(c);
    // bench_size::<78>(c);
    // bench_size::<79>(c);
    // bench_size::<80>(c);
    bench_size::<81>(c);
    // bench_size::<82>(c);
    // bench_size::<83>(c);
    bench_size::<84>(c);
    // bench_size::<85>(c);
    // bench_size::<86>(c);
    // bench_size::<87>(c);
    // bench_size::<88>(c);
    // bench_size::<89>(c);
    // bench_size::<90>(c);
    // bench_size::<91>(c);
    // bench_size::<92>(c);
    // bench_size::<93>(c);
    // bench_size::<94>(c);
    // bench_size::<95>(c);
    bench_size::<96>(c);
    // bench_size::<97>(c);
    // bench_size::<98>(c);
    // bench_size::<99>(c);
    // bench_size::<100>(c);
    // bench_size::<101>(c);
    // bench_size::<102>(c);
    // bench_size::<103>(c);
    // bench_size::<104>(c);
    // bench_size::<105>(c);
    // bench_size::<106>(c);
    // bench_size::<107>(c);
    // bench_size::<108>(c);
    // bench_size::<109>(c);
    // bench_size::<110>(c);
    // bench_size::<111>(c);
    // bench_size::<112>(c);
    // bench_size::<113>(c);
    // bench_size::<114>(c);
    // bench_size::<115>(c);
    // bench_size::<116>(c);
    // bench_size::<117>(c);
    // bench_size::<118>(c);
    // bench_size::<119>(c);
    // bench_size::<120>(c);
    // bench_size::<121>(c);
    // bench_size::<122>(c);
    // bench_size::<123>(c);
    // bench_size::<124>(c);
    // bench_size::<125>(c);
    // bench_size::<126>(c);
    // bench_size::<127>(c);
    bench_size::<128>(c);
    // bench_size::<129>(c);
    // bench_size::<130>(c);
    // bench_size::<131>(c);
    // bench_size::<132>(c);
    // bench_size::<133>(c);
    // bench_size::<134>(c);
    // bench_size::<135>(c);
    // bench_size::<136>(c);
    // bench_size::<137>(c);
    // bench_size::<138>(c);
    // bench_size::<139>(c);
    // bench_size::<140>(c);
    // bench_size::<141>(c);
    // bench_size::<142>(c);
    // bench_size::<143>(c);
    bench_size::<144>(c);
    // bench_size::<145>(c);
    // bench_size::<146>(c);
    // bench_size::<147>(c);
    // bench_size::<148>(c);
    // bench_size::<149>(c);
    // bench_size::<150>(c);
    // bench_size::<151>(c);
    // bench_size::<152>(c);
    // bench_size::<153>(c);
    // bench_size::<154>(c);
    // bench_size::<155>(c);
    // bench_size::<156>(c);
    // bench_size::<157>(c);
    // bench_size::<158>(c);
    // bench_size::<159>(c);
    // bench_size::<160>(c);
    // bench_size::<161>(c);
    // bench_size::<162>(c);
    // bench_size::<163>(c);
    // bench_size::<164>(c);
    // bench_size::<165>(c);
    // bench_size::<166>(c);
    // bench_size::<167>(c);
    // bench_size::<168>(c);
    // bench_size::<169>(c);
    // bench_size::<170>(c);
    // bench_size::<171>(c);
    // bench_size::<172>(c);
    // bench_size::<173>(c);
    // bench_size::<174>(c);
    // bench_size::<175>(c);
    // bench_size::<176>(c);
    // bench_size::<177>(c);
    // bench_size::<178>(c);
    // bench_size::<179>(c);
    // bench_size::<180>(c);
    // bench_size::<181>(c);
    // bench_size::<182>(c);
    // bench_size::<183>(c);
    // bench_size::<184>(c);
    // bench_size::<185>(c);
    // bench_size::<186>(c);
    // bench_size::<187>(c);
    // bench_size::<188>(c);
    // bench_size::<189>(c);
    // bench_size::<190>(c);
    // bench_size::<191>(c);
    bench_size::<192>(c);
    // bench_size::<193>(c);
    // bench_size::<194>(c);
    // bench_size::<195>(c);
    // bench_size::<196>(c);
    // bench_size::<197>(c);
    // bench_size::<198>(c);
    // bench_size::<199>(c);
    // bench_size::<200>(c);
}

criterion_group!(benches, bench_comparisons);
criterion_main!(benches);
