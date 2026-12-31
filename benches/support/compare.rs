use monarch_butterfly::{FftScalar, fft, ifft};
use num_complex::Complex;
use rustfft::num_traits::FromPrimitive;
use rustfft::{FftDirection, FftNum};
use std::hint::black_box;
use std::time::{Duration, Instant};

pub trait Reference<T> {
    /// May overwrite the buffers.
    fn new(input: &mut [Complex<T>], output: &mut [Complex<T>], direction: FftDirection) -> Self;
    /// Gets the same buffers as `new`.
    fn process(&mut self, input: &[Complex<T>], output: &mut [Complex<T>]);
}

#[repr(align(64))]
struct Aligned<T, const N: usize>([Complex<T>; N]);

// Use the same optimizer barriers and caller buffers for both transforms.
#[inline(never)]
fn measure<T, const N: usize>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
    mut transform: impl FnMut(&[Complex<T>; N], &mut [Complex<T>; N]),
) -> f64 {
    let mut run = |iterations| {
        let start = Instant::now();
        for _ in 0..iterations {
            transform(black_box(input), black_box(&mut *output));
            black_box(&*output);
        }
        start.elapsed()
    };
    let mut iterations = 1u64;
    while run(iterations) < Duration::from_millis(5) {
        iterations *= 2;
    }
    let mut samples = [0.0; 3];
    for sample in &mut samples {
        *sample = run(iterations).as_nanos() as f64 / iterations as f64;
    }
    samples.sort_by(f64::total_cmp);
    samples[1]
}

fn compare<T: FftScalar + FftNum, R: Reference<T>, const N: usize, const INVERSE: bool>() {
    let cast = |v| <T as FromPrimitive>::from_f64(v).unwrap();
    let zero = Complex::new(T::zero(), T::zero());
    let mut input = Aligned([zero; N]);
    let mut output = Aligned([zero; N]);
    let direction = if INVERSE {
        FftDirection::Inverse
    } else {
        FftDirection::Forward
    };
    let mut reference = R::new(&mut input.0, &mut output.0, direction);
    input.0 = std::array::from_fn(|i| {
        let i = cast(i as f64);
        Complex::new(i * cast(0.1) + cast(0.25), -(i * cast(0.05) + cast(0.1)))
    });
    reference.process(&input.0, &mut output.0);
    let expected = output.0;
    let tolerance = if size_of::<T>() == 4 {
        cast(1e-3)
    } else {
        cast(1e-8)
    };

    let mut times = [0.0; 2];
    for (library, time) in times.iter_mut().enumerate() {
        output.0.fill(zero);
        *time = if library == 0 {
            measure(&input.0, &mut output.0, |x, y| {
                if INVERSE {
                    ifft::<N, _>(x, y)
                } else {
                    fft::<N, _>(x, y)
                }
            })
        } else {
            measure(&input.0, &mut output.0, |x, y| reference.process(x, y))
        };
        for (got, want) in output.0.iter().zip(expected) {
            assert!(
                (*got - want).norm() <= tolerance * (T::one() + want.norm()),
                "incorrect result at size {N}, {direction:?}, library {library}"
            );
        }
    }
    let [monarch, reference] = times;
    let precision = std::any::type_name::<T>();
    let direction = if INVERSE { "inverse" } else { "forward" };
    if csv() {
        println!("{N},{precision},{direction},{monarch:.6},{reference:.6}");
    } else {
        println!(
            "{N:>4}  {precision}  {direction}  {monarch:>10.2}  {reference:>10.2}  {:>7.3}",
            monarch / reference
        );
    }
}

pub fn run<F32: Reference<f32>, F64: Reference<f64>, const N: usize>() {
    compare::<f32, F32, N, false>();
    compare::<f32, F32, N, true>();
    compare::<f64, F64, N, false>();
    compare::<f64, F64, N, true>();
}

fn csv() -> bool {
    std::env::var_os("FFT_CSV").is_some()
}

pub fn print_header(reference: &str) {
    if !csv() {
        println!("Time in ns per transform. Ratios below 1 favor Monarch.");
        println!("   N  type direction  Monarch ns  {reference:>7} ns    ratio");
    }
}
