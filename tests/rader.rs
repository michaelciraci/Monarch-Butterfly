#![cfg(all(feature = "experimental-rader", not(feature = "force-direct-primes")))]

include!("support/prime_compare.rs");

compare_against_rustfft!(prime_17, 17);
compare_against_rustfft!(prime_19, 19);
compare_against_rustfft!(prime_23, 23);
compare_against_rustfft!(prime_29, 29);
compare_against_rustfft!(prime_31, 31);
compare_against_rustfft!(prime_37, 37);
compare_against_rustfft!(prime_41, 41);
compare_against_rustfft!(prime_43, 43);
compare_against_rustfft!(prime_61, 61);
compare_against_rustfft!(prime_67, 67);
compare_against_rustfft!(prime_71, 71);
compare_against_rustfft!(prime_73, 73);
