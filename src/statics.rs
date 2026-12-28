//! Tables in static memory.
//!
//! Stable Rust cannot borrow a generic constant as `&'static`, so these borrows are
//! written once per scalar. A borrow of a temporary would copy the table to the
//! stack on every call.
use crate::Complex;
use crate::primes::Rader;
use crate::primes::cyclic::{self, CyclicRoots};
use crate::roots::{from_f64_all, spread_all};
use crate::staged::{Convolution, Powers, StagedTables, Tables, stage_roots};

/// Other crates cannot name this trait, which seals `FftScalar`.
pub trait Statics: Sized + 'static {
    fn stage_roots<const R: usize, const INVERSE: bool, const P: usize, const Q: usize>()
    -> &'static [[Complex<Self>; Q]; P];

    fn powers<const R: usize>() -> &'static [[Self; 2]; R];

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
            fn stage_roots<const R: usize, const INVERSE: bool, const P: usize, const Q: usize>()
            -> &'static [[Complex<Self>; Q]; P] {
                const { &stage_roots::<$t, R, INVERSE, P, Q>() }
            }

            #[inline(always)]
            fn powers<const R: usize>() -> &'static [[Self; 2]; R] {
                const { &Powers::<$t, R>::TABLE }
            }

            #[inline(always)]
            fn cyclic_roots<const N: usize>() -> &'static CyclicRoots<Self> {
                const { &cyclic::roots::<$t, N>() }
            }

            #[inline(always)]
            fn rader_kernel<const N: usize, const M: usize, const INVERSE: bool>()
            -> &'static [[Complex<Self>; M]; 2] {
                const { &spread_all(&from_f64_all::<$t, M>(&Rader::<N, INVERSE>::spectrum::<M>())) }
            }

            #[inline(always)]
            fn rader_spectrum<const N: usize, const M: usize, const INVERSE: bool>()
            -> &'static [Complex<Self>; M] {
                const { &from_f64_all::<$t, M>(&Rader::<N, INVERSE>::spectrum::<M>()) }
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
