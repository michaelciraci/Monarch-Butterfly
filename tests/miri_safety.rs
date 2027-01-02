use monarch_butterfly::{Complex, FftScalar, fft, ifft};

fn check<const N: usize, T: FftScalar>(tolerance: T) {
    let scalar = |i| T::from(i).unwrap();
    let input: [_; N] = core::array::from_fn(|i| {
        Complex::new(scalar(i % 13) / scalar(13), scalar(i % 7) / scalar(7))
    });
    let mut spectrum = [Complex::new(T::zero(), T::zero()); N];
    let mut output = spectrum;
    fft::<N, _>(&input, &mut spectrum);
    ifft::<N, _>(&spectrum, &mut output);
    for (result, sample) in output.iter().zip(input) {
        let error = (*result / scalar(N) - sample).norm();
        assert!(
            error < tolerance,
            "size {N} {} error {:e}",
            core::any::type_name::<T>(),
            error.to_f64().unwrap()
        );
    }
}

macro_rules! round_trip {
    ($name:ident, $n:expr) => {
        #[test]
        fn $name() {
            check::<$n, f32>(1e-4);
            check::<$n, f64>(1e-10);
        }
    };
}

round_trip!(length_three, 3);
round_trip!(length_four, 4);
round_trip!(length_seven, 7);
round_trip!(length_eight, 8);
round_trip!(prime_several_registers, 23);
round_trip!(radix_two, 32);
round_trip!(radix_two_large, 128);
round_trip!(length_nine, 9);
round_trip!(two_pass_short_input_row, 10);
round_trip!(two_pass_overlapping_tiles, 35);
round_trip!(two_pass_single_tile, 40);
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
round_trip!(nested_rader, 263);
round_trip!(nested_padded_or_cyclic, 359);
