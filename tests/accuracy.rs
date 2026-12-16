use monarch_butterfly::*;
use num_complex::Complex;
// RustFFT 6.4.1's AVX Butterfly12 uses an 8-byte load on a 4-byte-aligned
// f32 pair under Miri. Keep Monarch's SIMD enabled and use a scalar reference.
#[cfg(not(all(miri, target_arch = "x86_64", target_feature = "avx")))]
use rustfft::FftPlanner as ReferencePlanner;
#[cfg(all(miri, target_arch = "x86_64", target_feature = "avx"))]
use rustfft::FftPlannerScalar as ReferencePlanner;

type Transform<T> = fn(&[Complex<T>], &mut [Complex<T>]);

#[path = "../benches/support/mod.rs"]
mod support;

fn compare<const N: usize, T: FftRoots<N> + rustfft::FftNum>(tolerance: T) {
    let cast = <T as FftScalar>::from_f64;
    let input: [_; N] =
        std::array::from_fn(|i| Complex::new(cast(i as f64 + 7.0), cast((i * i % 31) as f64)));
    let mut planner = ReferencePlanner::new();
    let forward = planner.plan_fft_forward(N);
    let inverse = planner.plan_fft_inverse(N);
    let mut spectrum = input;
    forward.process(&mut spectrum);
    let mut output = [Complex::new(T::zero(), T::zero()); N];
    for (transform, plan, samples, scale) in [
        (fft::<N, T> as Transform<T>, &forward, &input, T::one()),
        (ifft::<N, T>, &inverse, &spectrum, cast(N as f64)),
        (ifft::<N, T>, &inverse, &input, T::one()),
    ] {
        transform(samples, &mut output);
        let mut expected = *samples;
        plan.process(&mut expected);
        for (bin, (&actual, want)) in output.iter().zip(expected).enumerate() {
            for (a, b) in [(actual.re, want.re), (actual.im, want.im)] {
                assert!(
                    (a - b).abs() < tolerance * (scale + b.abs()),
                    "{N}-point {:?} bin {bin}: {actual:?} differs from {want:?}",
                    plan.fft_direction()
                );
            }
        }
    }
}

fn check<const N: usize>() {
    compare::<N, f32>(1e-3);
    compare::<N, f64>(1e-8);
}

#[test]
fn matches_rustfft() {
    support::for_sizes!(
        "1,2,7,9,12,17,21,27,33,35,55,64,81,96,109,128,162,181,192,200",
        check
    );
}
