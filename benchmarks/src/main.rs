//! cargo run --release -p benchmarks
//! Add --features fftw to include FFTW. FFT_SIZES=21,33 picks other lengths.
use monarch_butterfly::{Complex, fft, ifft};
use rustfft::{FftDirection, FftNum, FftPlanner};
use std::hint::black_box;
use std::time::Instant;

#[cfg(feature = "fftw")]
mod fftw;
#[cfg(feature = "fftw")]
use fftw::Scalar;
#[cfg(not(feature = "fftw"))]
use monarch_butterfly::FftScalar as Scalar;

/// Aligned to cache lines, so that timings are stable.
#[repr(align(64))]
struct Aligned<T, const N: usize>([Complex<T>; N]);

/// The median of three timings, in ns per call.
// With `map` instead of the outer loop, some lengths measured 25% slower.
fn time(len: usize, mut transform: impl FnMut()) -> f64 {
    let calls = 5_000_000 / len;
    let mut times = [0.0; 3];
    for time in &mut times {
        let start = Instant::now();
        for _ in 0..calls {
            transform();
        }
        *time = start.elapsed().as_nanos() as f64 / calls as f64;
    }
    times.sort_by(f64::total_cmp);
    times[1]
}

fn compare<T: Scalar + FftNum, const N: usize>(direction: FftDirection) {
    let one = Complex::new(T::one(), T::one());
    let Aligned(x) = &mut Aligned([one; N]);
    let Aligned(y) = &mut Aligned([one; N]);

    let monarch = match direction {
        FftDirection::Forward => time(N, || fft::<N, T>(black_box(x), black_box(y))),
        FftDirection::Inverse => time(N, || ifft::<N, T>(black_box(x), black_box(y))),
    };
    print!(
        "{N:>6}  {}   {direction}  {monarch:>9.2}",
        std::any::type_name::<T>()
    );

    let plan = FftPlanner::new().plan_fft(N, direction);
    let mut scratch = vec![one; plan.get_immutable_scratch_len()];
    let rustfft = time(N, || {
        plan.process_immutable_with_scratch(black_box(x), black_box(y), &mut scratch)
    });
    print!("  {rustfft:>9.2}  {:>5.2}", rustfft / monarch);

    #[cfg(feature = "fftw")]
    {
        let plan = fftw::Fftw::new(x, y, direction);
        x.fill(one); // Planning overwrites it.
        let fftw = time(N, || plan.process(black_box(x), black_box(y)));
        print!("  {fftw:>9.2}  {:>5.2}", fftw / monarch);
    }
    println!();
}

fn run<const N: usize>() {
    for direction in [FftDirection::Forward, FftDirection::Inverse] {
        compare::<f32, N>(direction);
        compare::<f64, N>(direction);
    }
}

fn main() {
    // Let the CPU reach full speed.
    let start = Instant::now();
    while start.elapsed().as_millis() < 200 {}

    println!("# Times in ns. Ratios are relative to Monarch.");
    println!("# size  type  direction  Monarch    RustFFT  ratio       FFTW  ratio");
    // From build.rs
    include!(concat!(env!("OUT_DIR"), "/run_sizes.rs"));
}
