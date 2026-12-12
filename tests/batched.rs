#![cfg(feature = "planner-audit-batched")]

include!("support/prime_compare.rs");

compare_against_rustfft!(size_8, 8);
compare_against_rustfft!(size_32, 32);
compare_against_rustfft!(size_36, 36);
compare_against_rustfft!(size_64, 64);
compare_against_rustfft!(size_72, 72);
compare_against_rustfft!(size_128, 128);
compare_against_rustfft!(size_144, 144);
