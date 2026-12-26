//! One pass per radix for any length built from the radix kernels.
//!
//! Lengths, strides and factors are values computed from N. Only the radix is
//! a const argument, so every length shares the same passes. The first pass
//! reads the input in digit-reversed blocks and transposes. Later passes work
//! in place, with W adjacent columns per butterfly, and end in natural order.
//!
//! [`mod@plan`] picks the radices, [`tables`] holds what a transform reads,
//! [`passes`] runs them and [`radix`] has the butterflies. [`large`] handles
//! primes above `MAX_LEN`.
use crate::factors::factorize;
use crate::with_const::with_const;
use crate::{Complex, FftScalar, SimdBackend};
use lanes::{keeps_interleaved, Layout, Select};
use large::{schedule, Convolution, Schedule};
use passes::{fixed_first, join, later, solo, solo_in_place, start, First, Start};
use plan::chosen;
use tables::Tables;

mod interleaved;
mod lanes;
mod large;
mod passes;
mod plan;
mod radix;
mod tables;

pub use plan::{plan, FirstPass};

/// The large prime at a level of nesting for length n, or 0.
const fn large_prime(mut n: usize, level: usize) -> usize {
    let mut i = 0;
    loop {
        let factors = factorize(n);
        let p = if factors.len == 0 {
            0
        } else {
            factors.factors[factors.len - 1]
        };
        if p <= crate::MAX_LEN {
            return 0;
        }
        i += 1;
        if i == level {
            return p;
        }
        n = p - 1;
    }
}

// One level of nested large primes: a convolution of length P - 1 whose own
// first pass can use the next level.
macro_rules! level {
    ($t:ty, $lanes:ident, $name:ident, $level:literal, $nested:expr, $load:expr) => {
        struct $name<const N: usize, const INV: bool>;
        impl<const N: usize, const INV: bool> $name<N, INV> {
            const P: usize = large_prime(N, $level);
            const M: usize = Self::P.saturating_sub(1);
            const TABLES: Tables<$t, Value, $lanes, N> = Tables::new(Self::M, &roots(Self::M));
            const SCHEDULE: Schedule<N> =
                schedule(Self::P, &Self::TABLES.order(Self::M, &$load), INV);
            const CONVOLUTION: Convolution<$t, N> = {
                let schedule = &Self::SCHEDULE;
                let mut factors = [Complex::new(0.0, 0.0); N];
                let mut i = 0;
                while i < N {
                    let w = schedule.factors[i];
                    factors[i] = Complex::new(w.re as $t, w.im as $t);
                    i += 1;
                }
                // Both directions share the forward inner transform.
                Convolution::new(schedule, factors, $name::<N, false>::inner)
            };

            fn inner(data: &mut [Complex<$t>]) {
                let first: Start<$t> = const {
                    let plan = chosen::<$t>(Self::M, $lanes);
                    match plan.first {
                        FirstPass::Lanes => {
                            with_const!(plan.radices[0], R => start::<$t, Value, $lanes, R>)
                        }
                        FirstPass::Solo => {
                            with_const!(plan.radices[0], R => solo_in_place::<$t, R>)
                        }
                        FirstPass::Large => $nested,
                    }
                };
                first(data);
                join(
                    const { &later::<$t, Value, $lanes, false, N>(Self::M) },
                    const { &Self::TABLES },
                    data,
                );
            }

            /// Transforms one column after another, each already in load order.
            #[inline(never)]
            fn columns(data: &mut [Complex<$t>]) {
                let convolution = const { &Self::CONVOLUTION };
                for column in data.chunks_exact_mut(const { Self::P }) {
                    convolution.run(column);
                }
            }
        }
    };
}

/// FFTs of any length whose factors all have kernels.
pub trait Staged: FftScalar {
    /// Columns per butterfly.
    const LANES: usize = <Self::Simd as SimdBackend<Self>>::LANES
        / if keeps_interleaved(size_of::<Complex<Self>>()) {
            2
        } else {
            1
        };

    fn staged<const N: usize, const INV: bool>(x: &[Complex<Self>], y: &mut [Complex<Self>]);
}

macro_rules! implement {
    ($t:ident) => {
        mod $t {
            use super::*;
            type Value = <Select<{ keeps_interleaved(size_of::<Complex<$t>>()) }> as Layout<$t>>::Value;
            const W: usize = <$t as Staged>::LANES;

            const fn roots<const N: usize>(n: usize) -> [Complex<$t>; N] {
                let mut roots = [Complex::new(0.0, 0.0); N];
                let mut i = 0;
                while i < n {
                    let root = super::large::root(i, n);
                    roots[i] = Complex::new(root.re as $t, root.im as $t);
                    i += 1;
                }
                roots
            }

            level!($t, W, Third, 3, unreachable!(), [0; N]);
            level!($t, W, Second, 2, Third::<N, false>::columns, Third::<N, false>::SCHEDULE.load);
            level!($t, W, Outer, 1, Second::<N, false>::columns, Second::<N, false>::SCHEDULE.load);

            /// A first pass with a prime above `MAX_LEN`.
            #[inline(never)]
            fn large_first<const N: usize, const INV: bool>(
                input: &[Complex<$t>],
                output: &mut [Complex<$t>],
                blocks: &[u32],
            ) {
                let load = const { &Outer::<N, INV>::SCHEDULE.load };
                let p = const { Outer::<N, INV>::P };
                assert!(input.len() == blocks.len() * p);
                for (c, &block) in blocks.iter().enumerate() {
                    let column = &mut output[block as usize..][..p];
                    for (y, &i) in column.iter_mut().zip(load) {
                        *y = input[c + i as usize * blocks.len()];
                    }
                    Outer::<N, INV>::columns(column);
                }
            }

            impl Staged for $t {
                fn staged<const N: usize, const INV: bool>(
                    x: &[Complex<Self>],
                    y: &mut [Complex<Self>],
                ) {
                    assert!(x.len() == N && y.len() == N);
                    // Selecting in a const block instantiates one first pass.
                    let first: First<$t> = const {
                        let plan = chosen::<$t>(N, W);
                        match plan.first {
                            FirstPass::Lanes => with_const!(
                                plan.radices[0], R => fixed_first::<$t, Value, W, R, INV, N>
                            ),
                            FirstPass::Solo => {
                                with_const!(plan.radices[0], R => solo::<$t, R, INV>)
                            }
                            FirstPass::Large => large_first::<N, INV>,
                        }
                    };
                    // Borrow the tables where the scalar is concrete, or LLVM
                    // may copy them to the stack.
                    let tables = const { &Tables::<$t, Value, W, N>::new(N, &roots(N)) };
                    let later = const { &later::<$t, Value, W, INV, N>(N) };
                    first(x, y, &tables.blocks[..const { N / chosen::<$t>(N, W).radices[0] }]);
                    join(later, tables, y);
                }
            }
        }
    };
}
implement!(f32);
implement!(f64);

#[cfg(test)]
mod tests {
    use super::*;
    use crate::FftRoots;

    // Small enough for Miri. 98 and 343 pad with eight lanes, 135 overlaps
    // its last columns and 64 divides into full vectors throughout. 74 runs
    // its first pass one column at a time.
    #[test]
    fn matches_the_definition() {
        fn check<const N: usize, const INV: bool>() {
            let x: [Complex<f64>; N] = core::array::from_fn(|i| {
                Complex::new((i * i % 31) as f64 - 15.0, (i * 7 % 13) as f64 - 6.0)
            });
            let single = x.map(|z| Complex::new(z.re as f32, z.im as f32));
            let mut y = [Complex::new(f64::NAN, f64::NAN); N];
            let mut y32 = [Complex::new(f32::NAN, f32::NAN); N];
            f64::staged::<N, INV>(&x, &mut y);
            f32::staged::<N, INV>(&single, &mut y32);
            for k in 0..N {
                let mut sum = Complex::new(0.0, 0.0);
                for (i, &z) in x.iter().enumerate() {
                    let w = <f64 as FftRoots<N>>::VALUES[i * k % N];
                    sum += z * if INV { w } else { w.conj() };
                }
                assert!((sum - y[k]).norm() < 1e-10 * N as f64, "{N} bin {k}");
                let y32 = Complex::new(y32[k].re as f64, y32[k].im as f64);
                assert!((sum - y32).norm() < 1e-4 * N as f64, "{N} f32 bin {k}");
            }
        }
        check::<64, false>();
        check::<98, true>();
        check::<135, false>();
        check::<343, true>();
        check::<74, false>();
        // 211 is a prime above MAX_LEN, and 467 leads to 233.
        check::<211, true>();
        if !cfg!(miri) {
            check::<422, false>();
            check::<467, true>();
        }
    }
}
