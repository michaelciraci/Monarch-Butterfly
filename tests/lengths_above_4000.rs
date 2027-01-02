// Takes minutes to compile, so plain `cargo test` skips it. Use `cargo test --release`.
#![cfg(not(debug_assertions))]

mod support;
use support::compare_with_rustfft;

// Powers of two
compare_with_rustfft!(length_4096, 4096);
compare_with_rustfft!(length_8192, 8192);
compare_with_rustfft!(length_16384, 16384);

// Squares of primes
compare_with_rustfft!(length_4489, 4489);
compare_with_rustfft!(length_5041, 5041);
compare_with_rustfft!(length_5329, 5329);
compare_with_rustfft!(length_6241, 6241);
compare_with_rustfft!(length_6889, 6889);
compare_with_rustfft!(length_7921, 7921);
compare_with_rustfft!(length_9409, 9409);
compare_with_rustfft!(length_10201, 10201);
compare_with_rustfft!(length_10609, 10609);
compare_with_rustfft!(length_11449, 11449);
compare_with_rustfft!(length_11881, 11881);

// Primes above 200
compare_with_rustfft!(length_4099, 4099);
compare_with_rustfft!(length_9839, 9839);
compare_with_rustfft!(length_11393, 11393);

// Other lengths
compare_with_rustfft!(length_4784, 4784);
compare_with_rustfft!(length_5555, 5555);
compare_with_rustfft!(length_8109, 8109);
compare_with_rustfft!(length_8576, 8576);
compare_with_rustfft!(length_11639, 11639);
compare_with_rustfft!(length_45000, 45000);

#[test]
#[cfg(not(target_family = "wasm"))] // No threads
fn length_9839_needs_less_than_1_mib_of_stack() {
    let thread = std::thread::Builder::new().stack_size(1024 * 1024);
    thread.spawn(length_9839).unwrap().join().unwrap();
}
