//! Tables in static memory.
//!
//! Stable Rust cannot borrow a generic constant as `&'static`, so these borrows are
//! written once per scalar. A borrow of a temporary would copy the table to the
//! stack on every call.
use crate::Complex;
use crate::primes::Rader;
use crate::primes::cyclic::{self, CyclicRoots};
use crate::roots::{round_all, spread_all};
use crate::staged::{Convolution, Powers, StagedTables, Tables, stage_roots};

/// Other crates cannot name this trait, which seals `FftScalar`.
pub trait Statics: Sized + 'static {
    fn stage_roots<const D: usize, const INV: bool, const S: usize, const R: usize>()
    -> &'static [[Complex<Self>; R]; S];

    fn powers<const D: usize>() -> &'static [[Self; 2]; D];

    fn cyclic_roots<const N: usize>() -> &'static CyclicRoots<Self>;

    /// The spectrum of `Rader`, in the rows of `spread`.
    fn rader_kernel<const N: usize, const M: usize, const INVERSE: bool>()
    -> &'static [[Complex<Self>; M]; 2];

    /// The same, one coefficient each.
    fn rader_spectrum<const N: usize, const M: usize, const INVERSE: bool>()
    -> &'static [Complex<Self>; M];

    fn tables<K: StagedTables<Self, N>, const N: usize>() -> &'static Tables<Self, N>;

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
