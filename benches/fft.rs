//! Run with cargo bench, or FFT_SIZES=21,33 cargo bench.
use compare::Reference;
use num_complex::Complex;
use rustfft::{Fft, FftDirection, FftNum, FftPlanner};
use std::sync::Arc;

#[path = "support/compare.rs"]
mod compare;
mod support;

struct RustFft<T: FftNum> {
    plan: Arc<dyn Fft<T>>,
    scratch: Vec<Complex<T>>,
}

impl<T: FftNum> Reference<T> for RustFft<T> {
    fn new(input: &mut [Complex<T>], _: &mut [Complex<T>], direction: FftDirection) -> Self {
        let n = input.len();
        let plan = match std::env::var("FFT_REFERENCE").as_deref() {
            Err(std::env::VarError::NotPresent) | Ok("auto") => {
                FftPlanner::<T>::new().plan_fft(n, direction)
            }
            #[cfg(target_arch = "x86_64")]
            Ok("sse") => rustfft::FftPlannerSse::<T>::new()
                .expect("RustFFT SSE requires SSE4.1")
                .plan_fft(n, direction),
            _ => panic!("expected FFT_REFERENCE=auto or sse (x86_64 with SSE4.1)"),
        };
        let zero = Complex::new(T::zero(), T::zero());
        let scratch = vec![zero; plan.get_immutable_scratch_len()];
        Self { plan, scratch }
    }

    #[inline(always)]
    fn process(&mut self, input: &[Complex<T>], output: &mut [Complex<T>]) {
        self.plan
            .process_immutable_with_scratch(input, output, &mut self.scratch)
    }
}

fn run<const N: usize>() {
    compare::run::<RustFft<f32>, RustFft<f64>, N>();
}

fn main() {
    compare::print_header("RustFFT");
    support::for_sizes!("8,21,33,64,192", run);
}
