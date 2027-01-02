//! Tables in static memory.
//!
//! Stable Rust cannot borrow a generic constant as `&'static`, so these borrows are
//! written once per scalar. A borrow of a temporary would copy the table to the
//! stack on every call.
use crate::primes::Rader;
use crate::primes::cyclic::CyclicRoots;
use crate::roots::{from_f64_all, spread_all};
use crate::staged::{
    Convolution, LargePass, PaddedPass, PaddedTables, Powers, StageVector, StagedTables, Tables,
    stage_roots,
};
use crate::{Complex, FftScalar};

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

    fn padded<const N: usize, const M: usize, const INVERSE: bool>()
    -> &'static PaddedTables<Self, M>
    where
        Self: FftScalar;

    fn tables<V: StageVector<Self, W>, const W: usize, const N: usize, const INNER: bool>()
    -> &'static Tables<Self, N>
    where
        Self: FftScalar;

    fn convolution<V: StageVector<Self, W>, const W: usize, const N: usize, const INVERSE: bool>()
    -> &'static Convolution<Self, N>
    where
        Self: FftScalar;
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
                const { &CyclicRoots::<$t>::new::<N>() }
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
            fn padded<const N: usize, const M: usize, const INVERSE: bool>()
            -> &'static PaddedTables<Self, M> {
                const { &PaddedPass::<$t, N, M, INVERSE>::TABLES }
            }

            #[inline(always)]
            fn tables<
                V: StageVector<Self, W>,
                const W: usize,
                const N: usize,
                const INNER: bool,
            >() -> &'static Tables<Self, N> {
                const { &StagedTables::<$t, V, W, N, INNER>::TABLES }
            }

            #[inline(always)]
            fn convolution<
                V: StageVector<Self, W>,
                const W: usize,
                const N: usize,
                const INVERSE: bool,
            >() -> &'static Convolution<Self, N> {
                const { &LargePass::<$t, V, W, N, INVERSE>::CONVOLUTION }
            }
        }
    };
}
implement!(f32);
implement!(f64);
