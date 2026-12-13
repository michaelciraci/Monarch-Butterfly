#![cfg(any(
    feature = "planner-audit-batched",
    feature = "planner-audit-interleaved"
))]

include!("support/prime_compare.rs");

compare_against_rustfft!(size_8, 8);
compare_against_rustfft!(size_16, 16);
compare_against_rustfft!(size_17, 17);
compare_against_rustfft!(size_24, 24);
compare_against_rustfft!(size_32, 32);
compare_against_rustfft!(size_36, 36);
compare_against_rustfft!(size_48, 48);
compare_against_rustfft!(size_64, 64);
compare_against_rustfft!(size_72, 72);
compare_against_rustfft!(size_96, 96);
compare_against_rustfft!(size_128, 128);
compare_against_rustfft!(size_144, 144);
#[cfg(feature = "planner-audit-interleaved")]
compare_against_rustfft!(size_192, 192);

#[cfg(feature = "planner-audit-interleaved")]
mod radix_ten {
    use super::*;
    compare_against_rustfft!(size_40, 40);
    compare_against_rustfft!(size_60, 60);
    compare_against_rustfft!(size_80, 80);
    compare_against_rustfft!(size_120, 120);
    compare_against_rustfft!(size_160, 160);
}

#[cfg(feature = "planner-audit-interleaved")]
mod radix_eleven {
    use super::*;
    compare_against_rustfft!(size_44, 44);
    compare_against_rustfft!(size_88, 88);
    compare_against_rustfft!(size_132, 132);
    compare_against_rustfft!(size_176, 176);
}

#[cfg(all(feature = "simd-audit-fma", not(feature = "planner-audit-square")))]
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

#[cfg(all(feature = "planner-audit-batched", feature = "simd-audit-fma"))]
#[test]
fn interleaved_matches_rustfft() {
    macro_rules! check {
        ($kernel:ident, $ty:ty, $n:literal, $tol:literal) => {{
            // Keep each monomorphization in its own frame in debug builds.
            #[inline(never)]
            fn check_case() {
                let mut planner = ReferencePlanner::<$ty>::new();
                let input: [_; $n] = std::array::from_fn(|i| {
                    Complex::new((i * i % 31) as $ty / 7.0, (i * 11 % 17) as $ty / 5.0)
                });
                let mut expected = input;
                planner.plan_fft_forward($n).process(&mut expected);
                let forward = $kernel::<_, $n, false>(&input);
                assert_slice_equal!(forward, expected, $tol);
                expected = input;
                planner.plan_fft_inverse($n).process(&mut expected);
                let inverse = $kernel::<_, $n, true>(&input);
                assert_slice_equal!(inverse, expected, $tol);
                #[cfg(feature = "planner-audit-square")]
                if matches!($n, 16 | 64) || cfg!(feature = "planner-audit-interleaved") {
                    assert_eq!(fft::<$n, _, _>(input), forward);
                    assert_eq!(ifft::<$n, _, _>(input.as_slice()), inverse);
                }
            }
            check_case();
        }};
    }
    check!(audit_square, f32, 16, 0.0001);
    check!(audit_square, f32, 64, 0.0001);
    check!(audit_square, f64, 16, 1e-11);
    check!(audit_square, f64, 64, 1e-11);
    check!(audit_rectangle, f32, 32, 0.0001);
    check!(audit_rectangle, f32, 128, 0.0001);
    check!(audit_rectangle, f64, 32, 1e-11);
    check!(audit_rectangle, f64, 128, 1e-11);
}
