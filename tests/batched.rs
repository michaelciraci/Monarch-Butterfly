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
