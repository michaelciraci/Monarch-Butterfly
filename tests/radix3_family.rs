include!("support/prime_compare.rs");

compare_against_rustfft!(size_6, 6);
compare_against_rustfft!(size_12, 12);
compare_against_rustfft!(size_24, 24);
compare_against_rustfft!(size_48, 48);
compare_against_rustfft!(size_96, 96);
compare_against_rustfft!(size_192, 192);
