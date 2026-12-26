//! Tables borrowed from static memory.
//!
//! Stable Rust cannot borrow a generic constant as `&'static`, because it
//! cannot rule out interior mutability in an unknown scalar. A borrow of a
//! temporary compiles, but LLVM may then copy the whole table to the stack on
//! every call. So these borrows are written once for f32 and once for f64.
//! This is the only code that needs a concrete scalar.
use crate::Complex;
use crate::primes::Rader;
use crate::primes::cyclic::{self, CyclicRoots};
use crate::roots::{round_all, spread_all};
use crate::staged::{Convolution, Powers, StagedTables, Tables, stage_roots};

/// Tables for one scalar. Like `Arithmetic`, no other crate can name it, which
/// seals `FftScalar`.
pub trait Statics: Sized + 'static {
    /// Twiddles to join R transforms of length S inside a butterfly.
    fn stage_roots<const D: usize, const INV: bool, const S: usize, const R: usize>()
    -> &'static [[Complex<Self>; R]; S];

    /// Coefficients of the direct prime butterfly in the staged engine.
    fn powers<const D: usize>() -> &'static [[Self; 2]; D];

    /// Coefficients of a standalone prime transform.
    fn cyclic_roots<const N: usize>() -> &'static CyclicRoots<Self>;

    /// Spectrum for Rader's convolution of length M, as the rows of `spread`.
    fn rader_kernel<const N: usize, const M: usize, const INVERSE: bool>()
    -> &'static [[Complex<Self>; M]; 2];

    /// The same for the staged engine, one coefficient each.
    fn rader_spectrum<const N: usize, const M: usize, const INVERSE: bool>()
    -> &'static [Complex<Self>; M];

    /// Twiddles and order of a staged transform.
    fn tables<K: StagedTables<Self, N>, const N: usize>() -> &'static Tables<Self, N>;

    /// Rader's convolution for a prime above `MAX_LEN`.
    fn convolution<K: StagedTables<Self, N>, const N: usize>() -> &'static Convolution<Self, N>;
}

macro_rules! implement {
    ($t:ty) => {
        impl Statics for $t {
            #[inline(always)]
            fn stage_roots<const D: usize, const INV: bool, const S: usize, const R: usize>()
            -> &'static [[Complex<Self>; R]; S] {
                const { &stage_roots::<$t, D, INV, S, R>() }
            }

            #[inline(always)]
            fn powers<const D: usize>() -> &'static [[Self; 2]; D] {
                const { &Powers::<$t, D>::TABLE }
            }

            #[inline(always)]
            fn cyclic_roots<const N: usize>() -> &'static CyclicRoots<Self> {
                const { &cyclic::roots::<$t, N>() }
            }

            #[inline(always)]
            fn rader_kernel<const N: usize, const M: usize, const INVERSE: bool>()
            -> &'static [[Complex<Self>; M]; 2] {
                // Round only after normalizing in f64.
                const { &spread_all(&round_all::<$t, M>(&Rader::<N, INVERSE>::spectrum::<M>())) }
            }

            #[inline(always)]
            fn rader_spectrum<const N: usize, const M: usize, const INVERSE: bool>()
            -> &'static [Complex<Self>; M] {
                const { &round_all::<$t, M>(&Rader::<N, INVERSE>::spectrum::<M>()) }
            }

            #[inline(always)]
            fn tables<K: StagedTables<Self, N>, const N: usize>() -> &'static Tables<Self, N> {
                const { &K::TABLES }
            }

            #[inline(always)]
            fn convolution<K: StagedTables<Self, N>, const N: usize>()
            -> &'static Convolution<Self, N> {
                const { &K::CONVOLUTION }
            }
        }
    };
}
implement!(f32);
implement!(f64);
