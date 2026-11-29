#![cfg(all(feature = "experimental-rader", not(feature = "force-direct-primes")))]

include!("support/prime_compare.rs");

compare_against_rustfft!(prime_89, 89);
compare_against_rustfft!(prime_97, 97);
compare_against_rustfft!(prime_101, 101);
compare_against_rustfft!(prime_109, 109);
compare_against_rustfft!(prime_113, 113);
compare_against_rustfft!(prime_127, 127);
compare_against_rustfft!(prime_151, 151);
compare_against_rustfft!(prime_163, 163);
compare_against_rustfft!(prime_181, 181);
compare_against_rustfft!(prime_193, 193);
compare_against_rustfft!(prime_197, 197);
compare_against_rustfft!(prime_199, 199);
