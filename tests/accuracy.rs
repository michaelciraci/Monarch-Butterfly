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
    // A long ramp has a large DC term and severe cancellation in individual
    // components. Exercise every bin with bounded, broadband input as well.
    let large_power =
        N >= 256 && N.is_power_of_two() && (N == 8192 || cfg!(feature = "planner-audit-powers"));
    let mut state = 17u32;
    let mut sample = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        cast(state as f64 / u32::MAX as f64 - 0.5)
    };
    let input: [_; N] = std::array::from_fn(|i| {
        if large_power {
            Complex::new(sample(), sample())
        } else {
            Complex::new(cast(i as f64 + 7.0), cast((i * i % 31) as f64))
        }
    });
    let mut planner = ReferencePlanner::new();
    let forward = planner.plan_fft_forward(N);
    let inverse = planner.plan_fft_inverse(N);
    if large_power {
        let ramp: Vec<_> = (0..N)
            .map(|i| Complex::new(cast(i as f64 + 7.0), cast((i * i % 31) as f64)))
            .collect();
        for (transform, plan) in [
            (fft::<N, T> as Transform<T>, &forward),
            (ifft::<N, T>, &inverse),
        ] {
            let mut actual = ramp.clone();
            let mut expected = ramp.clone();
            transform(&ramp, &mut actual);
            plan.process(&mut expected);
            let mut error = T::zero();
            let mut energy = T::zero();
            for (a, b) in actual.iter().zip(expected) {
                error = error + (*a - b).norm_sqr();
                energy = energy + b.norm_sqr();
            }
            let bound = if size_of::<T>() == 4 {
                cast(1e-6)
            } else {
                cast(1e-12)
            };
            assert!(
                error < bound * bound * energy,
                "{N}-point relative L2 error too large"
            );
        }
    }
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
