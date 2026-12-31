//! cargo bench --bench fftw
//! If the linker can't find FFTW, set LIBRARY_PATH (and LD_LIBRARY_PATH on Linux).
use compare::Reference;
use num_complex::{Complex32, Complex64};
use rustfft::FftDirection;
use std::ffi::{c_int, c_uint, c_void};

#[path = "support/compare.rs"]
mod compare;
mod support;

type Plan = *mut c_void;
const PATIENT: c_uint = 1 << 5;

#[rustfmt::skip]
#[link(name = "fftw3")]
#[link(name = "fftw3f")]
unsafe extern "C" {
    fn fftwf_plan_dft_1d(n: c_int, x: *mut Complex32, y: *mut Complex32, sign: c_int, flags: c_uint) -> Plan;
    fn fftw_plan_dft_1d(n: c_int, x: *mut Complex64, y: *mut Complex64, sign: c_int, flags: c_uint) -> Plan;
    fn fftwf_execute_dft(plan: Plan, x: *mut Complex32, y: *mut Complex32);
    fn fftw_execute_dft(plan: Plan, x: *mut Complex64, y: *mut Complex64);
    fn fftwf_destroy_plan(plan: Plan);
    fn fftw_destroy_plan(plan: Plan);
}

fn sign(direction: FftDirection) -> c_int {
    match direction {
        FftDirection::Forward => -1,
        FftDirection::Inverse => 1,
    }
}

struct Fftw {
    plan: Plan,
    destroy: unsafe extern "C" fn(Plan),
}

impl Drop for Fftw {
    fn drop(&mut self) {
        // SAFETY: destroy matches the plan's precision, and the plan is not used again.
        unsafe { (self.destroy)(self.plan) }
    }
}

// SAFETY: plans run on the buffers they were made for, and FFTW does not write to x.
impl Reference<f32> for Fftw {
    fn new(x: &mut [Complex32], y: &mut [Complex32], direction: FftDirection) -> Self {
        let (n, sign) = (x.len() as c_int, sign(direction));
        Self {
            plan: unsafe { fftwf_plan_dft_1d(n, x.as_mut_ptr(), y.as_mut_ptr(), sign, PATIENT) },
            destroy: fftwf_destroy_plan,
        }
    }

    #[inline(always)]
    fn process(&mut self, x: &[Complex32], y: &mut [Complex32]) {
        unsafe { fftwf_execute_dft(self.plan, x.as_ptr().cast_mut(), y.as_mut_ptr()) }
    }
}

impl Reference<f64> for Fftw {
    fn new(x: &mut [Complex64], y: &mut [Complex64], direction: FftDirection) -> Self {
        let (n, sign) = (x.len() as c_int, sign(direction));
        Self {
            plan: unsafe { fftw_plan_dft_1d(n, x.as_mut_ptr(), y.as_mut_ptr(), sign, PATIENT) },
            destroy: fftw_destroy_plan,
        }
    }

    #[inline(always)]
    fn process(&mut self, x: &[Complex64], y: &mut [Complex64]) {
        unsafe { fftw_execute_dft(self.plan, x.as_ptr().cast_mut(), y.as_mut_ptr()) }
    }
}

fn run<const N: usize>() {
    compare::run::<Fftw, Fftw, N>();
}

fn main() {
    compare::print_header("FFTW");
    support::for_sizes!("8,21,33,64,192", run);
}
