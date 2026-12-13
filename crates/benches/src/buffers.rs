//! Matched timings for the full sweep and the focused buffer-layout audit.
use super::api;
use monarch_butterfly::FftRoots;
use num_complex::Complex;
use std::hint::black_box;
use std::time::{Duration, Instant};

// Use identical caller buffers and optimizer barriers for both libraries.
#[inline(never)]
fn borrowed<T, const N: usize>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
    iterations: u64,
    mut transform: impl FnMut(&[Complex<T>; N], &mut [Complex<T>; N]),
) -> Duration {
    let start = Instant::now();
    for _ in 0..iterations {
        transform(black_box(input), black_box(&mut *output));
        black_box(&*output);
    }
    start.elapsed()
}

#[inline(never)]
pub(super) fn compare<T: FftRoots<N> + rustfft::FftNum, const N: usize, const INVERSE: bool>(
    launch: usize,
    shifted: bool,
    mut sample: impl FnMut(&str, usize, usize, &mut dyn FnMut(u64) -> Duration),
) {
    // Leave space for the largest supported FFT and a 48-byte offset.
    const CAPACITY: usize = 200 + 48 / size_of::<Complex<f32>>();
    #[repr(align(64))]
    struct Aligned<T>([Complex<T>; CAPACITY]);
    let zero = Complex::new(T::zero(), T::zero());
    let mut src = Box::new(Aligned([zero; CAPACITY]));
    let mut dst = Box::new(Aligned([zero; CAPACITY]));
    let cast = <T as monarch_butterfly::FftScalar>::from_f64;
    let values: [Complex<T>; N] = std::array::from_fn(|i| {
        let i = cast(i as f64);
        Complex::new(i * cast(0.1) + cast(0.25), -(i * cast(0.05) + cast(0.1)))
    });
    let direction = if INVERSE {
        rustfft::FftDirection::Inverse
    } else {
        rustfft::FftDirection::Forward
    };
    let plan = rustfft::FftPlanner::<T>::new().plan_fft(N, direction);
    let mut scratch = vec![zero; plan.get_immutable_scratch_len()];
    let mut expected = values;
    plan.process(&mut expected);

    let mut layouts = [(0, 0), (16, 0), (32, 0), (48, 0), (0, 16), (0, 32), (0, 48)];
    let count = if shifted { layouts.len() } else { 1 };
    let layouts = &mut layouts[..count];
    layouts.rotate_left(launch % count);
    for &(a, b) in layouts.iter() {
        let i = a / size_of::<Complex<T>>();
        let j = b / size_of::<Complex<T>>();
        src.0[i..i + N].copy_from_slice(&values);
        let input: &[_; N] = src.0[i..i + N].try_into().unwrap();
        let output: &mut [_; N] = (&mut dst.0[j..j + N]).try_into().unwrap();
        assert_eq!(input.as_ptr().addr() % 64, a);
        assert_eq!(output.as_ptr().addr() % 64, b);

        let mut order = ["borrowed", "rustfft"];
        if launch % 2 == 1 {
            order.reverse();
        }
        for mode in order {
            output.fill(zero);
            match mode {
                "borrowed" => sample(mode, a, b, &mut |n| {
                    borrowed(input, output, n, api::borrowed::<N, INVERSE, T>)
                }),
                "rustfft" => sample(mode, a, b, &mut |n| {
                    borrowed(input, output, n, |x, y| {
                        plan.process_immutable_with_scratch(x, y, &mut scratch);
                    })
                }),
                _ => unreachable!(),
            }
            let tolerance = if size_of::<T>() == 4 {
                cast(1e-3)
            } else {
                cast(1e-8)
            };
            for (got, want) in output.iter().zip(expected) {
                assert!(
                    (*got - want).norm() <= tolerance * (T::one() + want.norm()),
                    "incorrect {mode} result at size {N}, inverse={INVERSE}, offsets {a}/{b}"
                );
            }
        }
    }
}
