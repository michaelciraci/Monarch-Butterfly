use monarch_butterfly::*;
use num_complex::Complex;
use rustfft::num_traits::FromPrimitive;
// RustFFT 6.4.1's AVX Butterfly12 uses an 8-byte load on a 4-byte-aligned
// f32 pair under Miri. Keep Monarch's SIMD enabled and use a scalar reference.
#[cfg(not(all(miri, target_arch = "x86_64", target_feature = "avx")))]
use rustfft::FftPlanner as ReferencePlanner;
#[cfg(all(miri, target_arch = "x86_64", target_feature = "avx"))]
use rustfft::FftPlannerScalar as ReferencePlanner;

type Transform<T> = fn(&[Complex<T>], &mut [Complex<T>]);

#[test]
fn optimized_paths_match_rustfft_in_both_directions() {
    fn check<const N: usize, T: FftScalar + rustfft::FftNum>(tolerance: T) {
        let cast = |v| <T as FromPrimitive>::from_f64(v).unwrap();
        let dense: [Complex<T>; N] = core::array::from_fn(|i| {
            let re = (i * 13 % 31) as f64 / 31.0 - 0.5;
            let im = (i * i % 17) as f64 / 17.0 - 0.5;
            Complex::new(cast(re), cast(im))
        });
        let mut impulse = [Complex::new(T::zero(), T::zero()); N];
        impulse[(N / 4).saturating_sub(1)] = Complex::new(cast(0.75), cast(-0.25));

        let mut planner = ReferencePlanner::new();
        let forward = planner.plan_fft_forward(N);
        let inverse = planner.plan_fft_inverse(N);
        for input in [dense, impulse] {
            let mut actual = [Complex::new(T::zero(), T::zero()); N];
            for (transform, plan) in [
                (fft::<N, T> as Transform<T>, &forward),
                (ifft::<N, T>, &inverse),
            ] {
                transform(&input, &mut actual);
                let mut expected = input;
                plan.process(&mut expected);
                for (bin, (actual, expected)) in actual.into_iter().zip(expected).enumerate() {
                    assert!(
                        (actual - expected).norm() < tolerance,
                        "{N}-point {:?} bin {bin}: {actual:?} differs from {expected:?}",
                        plan.fft_direction()
                    );
                }
            }
        }
    }

    check::<3, _>(1e-6_f32);
    check::<5, _>(1e-6_f32);
    check::<8, _>(1e-5_f32);
    check::<9, _>(1e-5_f32);
    check::<9, _>(1e-11_f64);
    check::<10, _>(1e-5_f32);
    check::<10, _>(1e-11_f64);
    check::<14, _>(1e-5_f32);
    check::<14, _>(1e-11_f64);
    check::<15, _>(1e-5_f32);
    check::<16, _>(1e-5_f32);
    check::<18, _>(1e-5_f32);
    check::<22, _>(1e-5_f32);
    check::<22, _>(1e-11_f64);
    check::<24, _>(1e-5_f32);
    check::<25, _>(1e-5_f32);
    check::<26, _>(1e-5_f32);
    check::<26, _>(1e-11_f64);
    check::<27, _>(1e-5_f32);
    check::<27, _>(1e-11_f64);
    check::<81, _>(2e-5_f32);
    check::<81, _>(1e-11_f64);
    check::<32, _>(1e-5_f32);
    check::<34, _>(2e-5_f32);
    check::<34, _>(1e-11_f64);
    check::<57, _>(2e-5_f32);
    check::<57, _>(1e-11_f64);
    check::<48, _>(1e-5_f32);
    check::<48, _>(1e-11_f64);
    check::<52, _>(1e-5_f32);
    check::<64, _>(1e-5_f32);
    check::<96, _>(1e-5_f32);
    check::<96, _>(1e-11_f64);
    check::<98, _>(2e-5_f32);
    check::<104, _>(2e-5_f32);
    check::<161, _>(2e-5_f32);
    check::<161, _>(1e-11_f64);
    check::<147, _>(1e-11_f64);
    check::<162, _>(2e-5_f32);
    check::<169, _>(1e-11_f64);
    check::<192, _>(2e-5_f32);
    check::<193, _>(2e-5_f32);
    check::<195, _>(1e-11_f64);
    check::<196, _>(2e-5_f32);
    check::<198, _>(2e-5_f32);

    check::<29, _>(1e-5_f32);
    check::<97, _>(2e-5_f32);
    check::<179, _>(2e-5_f32);
    check::<199, _>(2e-5_f32);
    check::<199, _>(1e-11_f64);

    check::<47, _>(1e-5_f32);
    check::<47, _>(1e-11_f64);
    check::<94, _>(2e-5_f32);
    check::<167, _>(2e-5_f32);
    check::<167, _>(1e-11_f64);
}
