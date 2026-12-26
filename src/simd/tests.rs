use super::{F32, F64, FftScalar, Vector, X86_FMA};
use core::array::from_fn;

const FUSED: bool = X86_FMA || cfg!(target_arch = "aarch64");

fn lanes<T: FftScalar, V: Vector<T>, const N: usize>(value: V) -> [T; N] {
    assert_eq!(V::LANES, N);
    let mut out = [T::zero(); N];
    // SAFETY: The array holds every lane.
    unsafe { V::store(out.as_mut_ptr(), value) };
    out
}

#[test]
fn multiply_add_respects_target() {
    // The product rounds to 1 unless it is fused.
    let e = f32::EPSILON;
    let x = F32::splat(1.0 + e).mul_add(F32::splat(1.0 - e), F32::splat(-1.0));
    assert_eq!(lanes(x), [if FUSED { -e * e } else { 0.0 }; F32::LANES]);
    let e = f64::EPSILON;
    let x = F64::splat(1.0 + e).mul_add(F64::splat(1.0 - e), F64::splat(-1.0));
    assert_eq!(lanes(x), [if FUSED { -e * e } else { 0.0 }; F64::LANES]);
}

#[test]
fn reverses_all_lanes() {
    let mut input: [f32; F32::LANES] = from_fn(|i| i as f32);
    // SAFETY: The array fills one register.
    let output = lanes(unsafe { F32::load(input.as_ptr()) }.reverse_lanes());
    input.reverse();
    assert_eq!(input, output);
    let mut input: [f64; F64::LANES] = from_fn(|i| i as f64);
    // SAFETY: As above.
    let output = lanes(unsafe { F64::load(input.as_ptr()) }.reverse_lanes());
    input.reverse();
    assert_eq!(input, output);
}

#[test]
fn split_preserves_sample_pairs() {
    fn check<T: FftScalar + core::fmt::Debug, const N: usize>() {
        let input =
            from_fn(|i| crate::Complex::new(T::from(2 * i).unwrap(), T::from(2 * i + 1).unwrap()));
        let [re, im] = T::Simd::split_lanes(super::load_samples::<T, _, N>(&input));
        let real: [T; N] = lanes(re);
        let imag: [T; N] = lanes(im);
        for i in 0..N {
            let sample = input[T::Simd::order(i)];
            assert_eq!((real[i], imag[i]), (sample.re, sample.im));
        }
        let mut output = [input[0]; N];
        super::store_samples(T::Simd::join_lanes([re, im]), &mut output);
        assert_eq!(output, input);
    }
    check::<f32, { F32::LANES }>();
    check::<f64, { F64::LANES }>();
}

#[test]
fn transposes_scalars_and_whole_samples() {
    fn check<T: FftScalar + core::fmt::Debug, const N: usize, const S: usize>() {
        let rows: [T::Simd; N] = from_fn(|i| {
            let row: [T; N] = from_fn(|j| T::from(i * N + j).unwrap());
            assert_eq!(N, T::Simd::LANES);
            // SAFETY: The row holds one register.
            unsafe { T::Simd::load(row.as_ptr()) }
        });
        for (i, row) in T::Simd::transpose(rows).into_iter().enumerate() {
            let expected: [T; N] = from_fn(|j| T::from(j * N + i).unwrap());
            assert_eq!(lanes(row), expected);
        }
        let samples = *rows.first_chunk::<S>().unwrap();
        for (i, row) in T::Simd::transpose_samples(samples).into_iter().enumerate() {
            let expected: [T; N] = from_fn(|j| T::from((j / 2) * N + 2 * i + j % 2).unwrap());
            assert_eq!(lanes(row), expected);
        }
    }
    check::<f32, { F32::LANES }, { F32::LANES / 2 }>();
    check::<f64, { F64::LANES }, { F64::LANES / 2 }>();
}
