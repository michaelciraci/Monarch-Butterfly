//! If the linker can't find FFTW, set LIBRARY_PATH (and LD_LIBRARY_PATH on Linux).
use monarch_butterfly::{Complex, FftScalar};
use rustfft::FftDirection;
use std::ffi::{c_int, c_uint, c_void};
use std::marker::PhantomData;

type Plan = *mut c_void;
type PlanDft<T> =
    unsafe extern "C" fn(c_int, *mut Complex<T>, *mut Complex<T>, c_int, c_uint) -> Plan;
type ExecuteDft<T> = unsafe extern "C" fn(Plan, *mut Complex<T>, *mut Complex<T>);

const PATIENT: c_uint = 1 << 5;

#[rustfmt::skip]
#[link(name = "fftw3")]
#[link(name = "fftw3f")]
unsafe extern "C" {
    fn fftwf_plan_dft_1d(n: c_int, x: *mut Complex<f32>, y: *mut Complex<f32>, sign: c_int, flags: c_uint) -> Plan;
    fn fftw_plan_dft_1d(n: c_int, x: *mut Complex<f64>, y: *mut Complex<f64>, sign: c_int, flags: c_uint) -> Plan;
    fn fftwf_execute_dft(plan: Plan, x: *mut Complex<f32>, y: *mut Complex<f32>);
    fn fftw_execute_dft(plan: Plan, x: *mut Complex<f64>, y: *mut Complex<f64>);
    fn fftwf_destroy_plan(plan: Plan);
    fn fftw_destroy_plan(plan: Plan);
}

pub trait Scalar: FftScalar {
    const PLAN: PlanDft<Self>;
    const EXECUTE: ExecuteDft<Self>;
    const DESTROY: unsafe extern "C" fn(Plan);
}

impl Scalar for f32 {
    const PLAN: PlanDft<f32> = fftwf_plan_dft_1d;
    const EXECUTE: ExecuteDft<f32> = fftwf_execute_dft;
    const DESTROY: unsafe extern "C" fn(Plan) = fftwf_destroy_plan;
}

impl Scalar for f64 {
    const PLAN: PlanDft<f64> = fftw_plan_dft_1d;
    const EXECUTE: ExecuteDft<f64> = fftw_execute_dft;
    const DESTROY: unsafe extern "C" fn(Plan) = fftw_destroy_plan;
}

pub struct Fftw<T: Scalar>(Plan, PhantomData<T>);

impl<T: Scalar> Fftw<T> {
    pub fn new(x: &mut [Complex<T>], y: &mut [Complex<T>], direction: FftDirection) -> Self {
        let n = x.len() as c_int;
        let sign = match direction {
            FftDirection::Forward => -1,
            FftDirection::Inverse => 1,
        };
        // SAFETY: both buffers have length n.
        let plan = unsafe { T::PLAN(n, x.as_mut_ptr(), y.as_mut_ptr(), sign, PATIENT) };
        Self(plan, PhantomData)
    }

    /// Takes the same buffers as `new`.
    #[inline(always)]
    pub fn process(&self, x: &[Complex<T>], y: &mut [Complex<T>]) {
        // SAFETY: the plan was made for these buffers, and FFTW does not write to x.
        unsafe { T::EXECUTE(self.0, x.as_ptr().cast_mut(), y.as_mut_ptr()) }
    }
}

impl<T: Scalar> Drop for Fftw<T> {
    fn drop(&mut self) {
        // SAFETY: the plan is not used again.
        unsafe { T::DESTROY(self.0) }
    }
}
