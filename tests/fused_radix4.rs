#![cfg(feature = "planner-audit-fused-radix4")]

include!("support/prime_compare.rs");

compare_against_rustfft!(size_12, 12);
compare_against_rustfft!(size_20, 20);
compare_against_rustfft!(size_28, 28);
compare_against_rustfft!(size_36, 36);
compare_against_rustfft!(size_48, 48);
compare_against_rustfft!(size_68, 68);
compare_against_rustfft!(size_72, 72);
compare_against_rustfft!(size_80, 80);
compare_against_rustfft!(size_88, 88);
compare_against_rustfft!(size_96, 96);
compare_against_rustfft!(size_120, 120);
compare_against_rustfft!(size_124, 124);
compare_against_rustfft!(size_128, 128);
compare_against_rustfft!(size_132, 132);
compare_against_rustfft!(size_160, 160);
compare_against_rustfft!(size_176, 176);
compare_against_rustfft!(size_188, 188);
compare_against_rustfft!(size_192, 192);
compare_against_rustfft!(size_200, 200);
