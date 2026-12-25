//! Shared split-complex storage and fixed-size FFT kernels.
use core::mem::MaybeUninit;
use num_complex::Complex;
use num_traits::Float;

mod cooley_tukey;
pub(crate) mod cyclic;
#[cfg(any(test, target_arch = "x86_64"))]
pub(crate) mod good_thomas;
mod odd;
mod prime;
mod rader;
mod radix2;
mod radix3;

pub(crate) use cooley_tukey::CooleyTukey;
pub(crate) use odd::OddButterfly;
pub(crate) use prime::PrimeButterfly;
pub(crate) use rader::Rader;
pub(crate) use radix2::Radix2Butterfly;
pub(crate) use radix3::{Radix3PowerOfTwo, Radix9Square};

#[derive(Copy, Clone)]
pub(crate) struct Split<T: Copy, const N: usize> {
    re: [T; N],
    im: [T; N],
}

/// Work storage for Cooley-Tukey stages. A stage writes every element in its
/// output range before a later stage reads that range, so scratch arrays do
/// not need to be initialized up front.
struct CooleyBuffer<T: Copy, const N: usize> {
    re: [MaybeUninit<T>; N],
    im: [MaybeUninit<T>; N],
}

impl<T: Copy, const N: usize> CooleyBuffer<T, N> {
    #[inline(always)]
    fn uninit() -> Self {
        Self {
            re: [const { MaybeUninit::uninit() }; N],
            im: [const { MaybeUninit::uninit() }; N],
        }
    }

    #[inline(always)]
    fn from_split(input: Split<T, N>) -> Self {
        let Split { re, im } = input;
        Self {
            // SAFETY: `MaybeUninit<T>` has the same layout as `T`; moving
            // initialized arrays into the scratch representation preserves
            // every element without copying.
            re: unsafe { core::ptr::read((&re as *const [T; N]).cast::<[MaybeUninit<T>; N]>()) },
            // SAFETY: Same layout guarantee as the real component array.
            im: unsafe { core::ptr::read((&im as *const [T; N]).cast::<[MaybeUninit<T>; N]>()) },
        }
    }

    #[inline(always)]
    fn read_re(&self, index: usize) -> T {
        // SAFETY: Cooley stages only read indices inside ranges previously
        // written by a base stage or by a completed child stage.
        unsafe { self.re[index].assume_init_read() }
    }

    #[inline(always)]
    fn read_im(&self, index: usize) -> T {
        // SAFETY: Cooley stages only read indices inside ranges previously
        // written by a base stage or by a completed child stage.
        unsafe { self.im[index].assume_init_read() }
    }

    #[inline(always)]
    fn write_re(&mut self, index: usize, value: T) {
        self.re[index].write(value);
    }

    #[inline(always)]
    fn write_im(&mut self, index: usize, value: T) {
        self.im[index].write(value);
    }

    #[inline(always)]
    fn into_split(self) -> Split<T, N> {
        let CooleyBuffer { re, im } = self;
        Split {
            // SAFETY: The top-level Cooley stage fills every output element
            // before returning, and MaybeUninit<T> has the same layout as T.
            re: unsafe { core::ptr::read((&re as *const [MaybeUninit<T>; N]).cast::<[T; N]>()) },
            // SAFETY: Same initialization and layout guarantees as above.
            im: unsafe { core::ptr::read((&im as *const [MaybeUninit<T>; N]).cast::<[T; N]>()) },
        }
    }
}

impl<T: Float + Copy, const N: usize> Split<T, N> {
    #[inline(always)]
    pub(crate) fn from_complex(input: &[Complex<T>; N]) -> Self {
        let mut re = [T::zero(); N];
        let mut im = [T::zero(); N];
        let mut i = 0;
        while i < N {
            re[i] = input[i].re;
            im[i] = input[i].im;
            i += 1;
        }
        Self { re, im }
    }

    #[inline(always)]
    pub(crate) fn write_complex(self, out: &mut [Complex<T>; N]) {
        let mut i = 0;
        while i < N {
            out[i] = Complex::new(self.re[i], self.im[i]);
            i += 1;
        }
    }
}
