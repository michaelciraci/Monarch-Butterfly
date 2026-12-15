include!("support/prime_compare.rs");

compare_against_rustfft!(size_8, 8);
compare_against_rustfft!(size_12, 12);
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
compare_against_rustfft!(size_192, 192);

mod factor_pairs {
    use super::*;
    compare_against_rustfft!(size_15, 15);
    compare_against_rustfft!(size_20, 20);
    compare_against_rustfft!(size_21, 21);
    compare_against_rustfft!(size_25, 25);
    compare_against_rustfft!(size_30, 30);
    compare_against_rustfft!(size_35, 35);
    compare_against_rustfft!(size_39, 39);
    compare_against_rustfft!(size_49, 49);
    compare_against_rustfft!(size_50, 50);
    compare_against_rustfft!(size_55, 55);
    compare_against_rustfft!(size_65, 65);
    compare_against_rustfft!(size_70, 70);
    compare_against_rustfft!(size_75, 75);
    compare_against_rustfft!(size_78, 78);
    compare_against_rustfft!(size_91, 91);
    compare_against_rustfft!(size_100, 100);
    compare_against_rustfft!(size_117, 117);
    compare_against_rustfft!(size_130, 130);
    compare_against_rustfft!(size_143, 143);
    compare_against_rustfft!(size_156, 156);
}

mod mixed_compositions {
    use super::*;
    compare_against_rustfft!(size_18, 18);
    compare_against_rustfft!(size_28, 28);
    compare_against_rustfft!(size_33, 33);
    compare_against_rustfft!(size_42, 42);
    compare_against_rustfft!(size_66, 66);
    compare_against_rustfft!(size_77, 77);
    compare_against_rustfft!(size_110, 110);
    compare_against_rustfft!(size_121, 121);
}

mod coprime_stages {
    use super::*;
    compare_against_rustfft!(size_45, 45);
    compare_against_rustfft!(size_105, 105);
    compare_against_rustfft!(size_126, 126);
    compare_against_rustfft!(size_135, 135);
    compare_against_rustfft!(size_140, 140);
    compare_against_rustfft!(size_150, 150);
    compare_against_rustfft!(size_162, 162);
    compare_against_rustfft!(size_165, 165);
    compare_against_rustfft!(size_180, 180);
    compare_against_rustfft!(size_198, 198);
    compare_against_rustfft!(size_200, 200);
}

mod radix_seven {
    use super::*;
    compare_against_rustfft!(size_56, 56);
    compare_against_rustfft!(size_84, 84);
    compare_against_rustfft!(size_112, 112);
    compare_against_rustfft!(size_168, 168);
}

mod radix_nine {
    use super::*;
    compare_against_rustfft!(size_27, 27);
    compare_against_rustfft!(size_54, 54);
    compare_against_rustfft!(size_63, 63);
    compare_against_rustfft!(size_81, 81);
    compare_against_rustfft!(size_90, 90);
    compare_against_rustfft!(size_99, 99);
    compare_against_rustfft!(size_108, 108);
}

mod radix_ten {
    use super::*;
    compare_against_rustfft!(size_40, 40);
    compare_against_rustfft!(size_60, 60);
    compare_against_rustfft!(size_80, 80);
    compare_against_rustfft!(size_120, 120);
    compare_against_rustfft!(size_160, 160);
}

mod radix_eleven {
    use super::*;
    compare_against_rustfft!(size_44, 44);
    compare_against_rustfft!(size_88, 88);
    compare_against_rustfft!(size_132, 132);
    compare_against_rustfft!(size_176, 176);
}

#[test]
fn interleaved_array_and_slice_inputs_match_rustfft() {
    macro_rules! check {
        ($ty:ty, $n:literal, $tol:literal) => {{
            // Keep each monomorphization in its own frame in debug builds.
            #[inline(never)]
            fn check_case() {
                let mut planner = ReferencePlanner::<$ty>::new();
                let input: [_; $n] = std::array::from_fn(|i| {
                    Complex::new((i * i % 31) as $ty / 7.0, (i * 11 % 17) as $ty / 5.0)
                });
                let mut expected = input;
                planner.plan_fft_forward($n).process(&mut expected);
                let mut output = [Complex::default(); $n];
                fft::<$n, _>(&input, &mut output);
                assert_slice_equal!(output, expected, $tol);
                expected = input;
                planner.plan_fft_inverse($n).process(&mut expected);
                ifft::<$n, _>(input.as_slice(), output.as_mut_slice());
                assert_slice_equal!(output, expected, $tol);
            }
            check_case();
        }};
    }
    check!(f32, 27, 0.0001);
    check!(f32, 54, 0.0001);
    check!(f64, 27, 1e-11);
    check!(f64, 54, 1e-11);
    check!(f32, 16, 0.0001);
    check!(f32, 64, 0.0001);
    check!(f64, 16, 1e-11);
    check!(f64, 64, 1e-11);
    check!(f32, 32, 0.0001);
    check!(f32, 128, 0.0001);
    check!(f64, 32, 1e-11);
    check!(f64, 128, 1e-11);
    // Reuse the output for an independent inverse after each second-pass layout.
    check!(f64, 165, 1e-11);
    check!(f64, 176, 1e-11);
    check!(f64, 162, 1e-11);
    check!(f64, 200, 1e-11);
}
