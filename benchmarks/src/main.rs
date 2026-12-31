//! cargo run --release -p benchmarks
//! Add --features fftw to include FFTW. FFT_SIZES=21,33 picks other lengths.
use monarch_butterfly::{Complex, fft, ifft};
use rustfft::{FftDirection, FftNum, FftPlanner};
use std::hint::black_box;
use std::time::Instant;

#[cfg(feature = "fftw")]
mod fftw;
#[path = "../../tests/support/mod.rs"]
mod support;

#[cfg(feature = "fftw")]
use fftw::Scalar;
#[cfg(not(feature = "fftw"))]
use monarch_butterfly::FftScalar as Scalar;

/// Each timing covers about this many samples, whatever the length.
const SAMPLES: usize = 5_000_000;

#[repr(align(64))]
struct Aligned<T, const N: usize>([Complex<T>; N]);

fn buffer<T: FftNum, const N: usize>() -> Aligned<T, N> {
    Aligned([Complex::new(T::one(), T::one()); N])
}

fn time_monarch<T: Scalar + FftNum, const N: usize>(direction: FftDirection) -> f64 {
    let (x, mut y) = (buffer::<T, N>(), buffer::<T, N>());
    let start = Instant::now();
    for _ in 0..SAMPLES / N {
        match direction {
            FftDirection::Forward => fft::<N, T>(black_box(&x.0), black_box(&mut y.0)),
            FftDirection::Inverse => ifft::<N, T>(black_box(&x.0), black_box(&mut y.0)),
        }
    }
    start.elapsed().as_nanos() as f64 / (SAMPLES / N) as f64
}

fn time_rustfft<T: FftNum, const N: usize>(direction: FftDirection) -> f64 {
    let (x, mut y) = (buffer::<T, N>(), buffer::<T, N>());
    let plan = FftPlanner::new().plan_fft(N, direction);
    let mut scratch = vec![x.0[0]; plan.get_immutable_scratch_len()];
    let start = Instant::now();
    for _ in 0..SAMPLES / N {
        plan.process_immutable_with_scratch(black_box(&x.0), black_box(&mut y.0), &mut scratch);
    }
    start.elapsed().as_nanos() as f64 / (SAMPLES / N) as f64
}

#[cfg(feature = "fftw")]
fn time_fftw<T: Scalar + FftNum, const N: usize>(direction: FftDirection) -> f64 {
    let (mut x, mut y) = (buffer::<T, N>(), buffer::<T, N>());
    let plan = fftw::Fftw::new(&mut x.0, &mut y.0, direction);
    x.0 = buffer().0; // Planning overwrites it.
    let start = Instant::now();
    for _ in 0..SAMPLES / N {
        plan.process(black_box(&x.0), black_box(&mut y.0));
    }
    start.elapsed().as_nanos() as f64 / (SAMPLES / N) as f64
}

fn median(mut times: [f64; 3]) -> f64 {
    times.sort_by(f64::total_cmp);
    times[1]
}

fn compare<T: Scalar + FftNum, const N: usize>(direction: FftDirection) {
    let times = [
        median([(); 3].map(|_| time_monarch::<T, N>(direction))),
        median([(); 3].map(|_| time_rustfft::<T, N>(direction))),
        #[cfg(feature = "fftw")]
        median([(); 3].map(|_| time_fftw::<T, N>(direction))),
    ];
    print!("{N:>6}  {}   {direction}", std::any::type_name::<T>());
    for time in times {
        print!("  {time:>9.2}");
    }
    for time in &times[1..] {
        print!("  {:>10.2}", time / times[0]);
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

    println!("# Times in ns, then how many times as fast Monarch is");
    if cfg!(feature = "fftw") {
        println!("# size  type  direction  Monarch    RustFFT       FFTW  vs RustFFT     vs FFTW");
    } else {
        println!("# size  type  direction  Monarch    RustFFT  vs RustFFT");
    }
    support::for_sizes!("8,21,33,64,192", run);
}
