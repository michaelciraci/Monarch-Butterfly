#![cfg(any(
    feature = "planner-audit-alternative",
    feature = "planner-audit-composite",
    feature = "planner-audit-bluestein",
    feature = "planner-audit-odd",
    feature = "planner-audit-radix3-first",
    feature = "planner-audit-fused-radix4"
))]

include!("support/prime_compare.rs");

compare_against_rustfft!(size_2, 2);
compare_against_rustfft!(size_9, 9);
compare_against_rustfft!(size_15, 15);
compare_against_rustfft!(size_21, 21);
compare_against_rustfft!(size_27, 27);
compare_against_rustfft!(size_81, 81);
compare_against_rustfft!(size_96, 96);
compare_against_rustfft!(size_128, 128);
compare_against_rustfft!(size_163, 163);
compare_against_rustfft!(size_192, 192);
compare_against_rustfft!(size_195, 195);
