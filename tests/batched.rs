#![cfg(feature = "planner-audit-batched")]

include!("support/prime_compare.rs");

compare_against_rustfft!(size_8, 8);
compare_against_rustfft!(size_32, 32);
compare_against_rustfft!(size_36, 36);
compare_against_rustfft!(size_64, 64);
compare_against_rustfft!(size_72, 72);
compare_against_rustfft!(size_128, 128);
compare_against_rustfft!(size_144, 144);

#[cfg(feature = "simd-audit-fma")]
#[test]
fn first_batch_width_preserves_fft64() {
    macro_rules! compare {
        ($ty:ty) => {{
            let x =
                std::array::from_fn(|i| Complex::new((i * i % 31) as $ty, (i * 11 % 17) as $ty));
            assert_eq!(audit_fft64::<_, false, true>(&x), fft::<64, _, _>(&x));
            assert_eq!(audit_fft64::<_, false, false>(&x), fft::<64, _, _>(&x));
            assert_eq!(audit_fft64::<_, true, true>(&x), ifft::<64, _, _>(&x));
            assert_eq!(audit_fft64::<_, true, false>(&x), ifft::<64, _, _>(&x));
        }};
    }
    compare!(f32);
    compare!(f64);
}

#[cfg(feature = "simd-audit-fma")]
#[test]
fn square_matches_rustfft() {
    macro_rules! check {
        ($ty:ty, $n:literal, $tol:literal) => {{
            let mut planner = ReferencePlanner::<$ty>::new();
            let input: [_; $n] = std::array::from_fn(|i| {
                Complex::new((i * i % 31) as $ty / 7.0, (i * 11 % 17) as $ty / 5.0)
            });
            let mut expected = input;
            planner.plan_fft_forward($n).process(&mut expected);
            let forward = audit_square::<_, $n, false>(&input);
            assert_slice_equal!(forward, expected, $tol);
            expected = input;
            planner.plan_fft_inverse($n).process(&mut expected);
            let inverse = audit_square::<_, $n, true>(&input);
            assert_slice_equal!(inverse, expected, $tol);
        }};
    }
    check!(f32, 16, 0.0001);
    check!(f32, 64, 0.0001);
    check!(f64, 16, 1e-11);
    check!(f64, 64, 1e-11);
}
