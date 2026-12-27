use monarch_butterfly::{fft, ifft};
use num_complex::Complex;

// Keep this target small enough to run under Miri. These sizes exercise the
// prime butterfly, mixed-radix in-place stages, and the specialized FFT paths.
macro_rules! round_trip {
    ($name:ident, $n:expr) => {
        #[test]
        fn $name() {
            let input32: [Complex<f32>; $n] = core::array::from_fn(|i| {
                Complex::new((i % 13) as f32 / 13.0, (i % 7) as f32 / 7.0)
            });
            let mut spectrum = [Complex::default(); $n];
            let mut result32 = [Complex::default(); $n];
            fft::<$n, _>(&input32, &mut spectrum);
            ifft::<$n, _>(&spectrum, &mut result32);
            for (result, input) in result32.iter().zip(input32) {
                let error = (*result / $n as f32 - input).norm();
                assert!(error < 1e-4, "size {} f32 error {}", $n, error);
            }

            let input64: [Complex<f64>; $n] = core::array::from_fn(|i| {
                Complex::new((i % 13) as f64 / 13.0, (i % 7) as f64 / 7.0)
            });
            let mut spectrum = [Complex::default(); $n];
            let mut result64 = [Complex::default(); $n];
            fft::<$n, _>(&input64, &mut spectrum);
            ifft::<$n, _>(&spectrum, &mut result64);
            for (result, input) in result64.iter().zip(input64) {
                let error = (*result / $n as f64 - input).norm();
                assert!(error < 1e-10, "size {} f64 error {}", $n, error);
            }
        }
    };
}

round_trip!(length_three, 3);
round_trip!(length_four, 4);
round_trip!(length_seven, 7);
round_trip!(prime_several_registers, 23);
round_trip!(radix_two, 32);
round_trip!(radix_two_large, 128);
round_trip!(length_nine, 9);
// On AVX f32, 10 ends in a partial store and 15 needs a partial load.
round_trip!(two_pass_short_output_row, 10);
round_trip!(two_pass_short_input_row, 15);
round_trip!(two_pass_overlapping_tiles, 40);
round_trip!(radix_three_power_of_two, 24);
round_trip!(mixed_radix_96, 96);
round_trip!(mixed_radix_192, 192);
round_trip!(radix_three, 81);
round_trip!(prime_single_batch, 31);
round_trip!(cyclic_prime, 47);
round_trip!(prime_batched, 53);
round_trip!(mixed_small_radices, 70);
round_trip!(mixed_radix_three, 93);
round_trip!(mixed_large_prime, 106);
// Four columns go through the staged 37-point Rader kernel.
round_trip!(staged_rader, 148);
// The direct 47-point kernel, across lanes.
round_trip!(staged_direct, 188);
round_trip!(large_prime, 103);
round_trip!(large_rader_or_prime, 163);
round_trip!(rader_eligible, 73);
round_trip!(padded_rader_or_prime, 167);
// The prime kernels read strided columns directly.
round_trip!(solo_cyclic, 214);
round_trip!(solo_rader, 218);
round_trip!(solo_padded_or_cyclic, 334);
// Rader gathers from the same block that receives the inner spectrum.
round_trip!(nested_rader, 263);
round_trip!(nested_padded_or_cyclic, 359);
