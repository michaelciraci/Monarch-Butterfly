//! Tables borrowed from static memory.
//!
//! Stable Rust cannot borrow a generic constant as `&'static`, because it
//! cannot rule out interior mutability in an unknown scalar. A borrow of a
//! temporary compiles, but LLVM may then copy the whole table to the stack on
//! every call. So these borrows are written once for f32 and once for f64.
//! This is the only code that needs a concrete scalar.
use crate::primes::cyclic::{self, CyclicRoots};
#[cfg(target_arch = "x86_64")]
use crate::primes::Rader;
#[cfg(target_arch = "x86_64")]
use crate::roots::round_all;
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
use crate::{
    staged::{stage_roots, Convolution, Powers, StagedTables, Tables},
    two_pass::tiled::{split_roots, SplitRoots},
    Complex,
};

/// Seals `FftScalar`, since no other crate can name this trait.
pub trait Statics: Sized + 'static {
    /// Twiddles between two passes over an H x C matrix.
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    fn split_roots<const N: usize, const H: usize, const C: usize>(
    ) -> &'static SplitRoots<Self, H, C>;

    /// Twiddles to join R transforms of length S inside a butterfly.
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    fn stage_roots<const D: usize, const INV: bool, const S: usize, const R: usize>(
    ) -> &'static [[Complex<Self>; R]; S];

    /// Coefficients of the direct prime butterfly in the staged engine.
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    fn powers<const D: usize>() -> &'static [[Self; 2]; D];

    /// Coefficients of a standalone prime transform.
    fn cyclic_roots<const N: usize>() -> &'static CyclicRoots<Self>;

    /// Spectrum for Rader's convolution, padded to length M.
    #[cfg(target_arch = "x86_64")]
    fn padded_kernel<const N: usize, const M: usize, const INVERSE: bool>(
    ) -> &'static [Complex<Self>; M];

    /// Twiddles and order of a staged transform.
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    fn tables<K: StagedTables<Self, N>, const N: usize>() -> &'static Tables<Self, N>;

    /// Rader's convolution for a prime above `MAX_LEN`.
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    fn convolution<K: StagedTables<Self, N>, const N: usize>() -> &'static Convolution<Self, N>;
}

macro_rules! implement {
    ($t:ty) => {
        impl Statics for $t {
            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            #[inline(always)]
            fn split_roots<const N: usize, const H: usize, const C: usize>(
            ) -> &'static SplitRoots<Self, H, C> {
                const { &split_roots::<$t, N, H, C>() }
            }

            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            #[inline(always)]
            fn stage_roots<const D: usize, const INV: bool, const S: usize, const R: usize>(
            ) -> &'static [[Complex<Self>; R]; S] {
                const { &stage_roots::<$t, D, INV, S, R>() }
            }

            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            #[inline(always)]
            fn powers<const D: usize>() -> &'static [[Self; 2]; D] {
                const { &Powers::<$t, D>::TABLE }
            }

            #[inline(always)]
            fn cyclic_roots<const N: usize>() -> &'static CyclicRoots<Self> {
                const { &cyclic::roots::<$t, N>() }
            }

            #[cfg(target_arch = "x86_64")]
            #[inline(always)]
            fn padded_kernel<const N: usize, const M: usize, const INVERSE: bool>(
            ) -> &'static [Complex<Self>; M] {
                // Round only after normalizing in f64.
                const { &round_all::<$t, M>(&Rader::<N, INVERSE>::padded_kernel::<M>()) }
            }

            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            #[inline(always)]
            fn tables<K: StagedTables<Self, N>, const N: usize>() -> &'static Tables<Self, N> {
                const { &K::TABLES }
            }

            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            #[inline(always)]
            fn convolution<K: StagedTables<Self, N>, const N: usize>(
            ) -> &'static Convolution<Self, N> {
                const { &K::CONVOLUTION }
            }
        }
    };
}
implement!(f32);
implement!(f64);
