#![cfg(feature = "planner-audit-base12")]

include!("support/prime_compare.rs");

compare_against_rustfft!(size_12, 12);
compare_against_rustfft!(size_72, 72);
compare_against_rustfft!(size_84, 84);
compare_against_rustfft!(size_96, 96);
compare_against_rustfft!(size_144, 144);
compare_against_rustfft!(size_192, 192);
