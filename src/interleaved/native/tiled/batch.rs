//! Benchmark entry points for simultaneous independent FFTs in native lanes.
use super::super::MixedValue;
use super::{butterfly, Complex, FftRoots, FftScalar, Pack, SimdBackend, Tile};
use crate::kernels::Rader;

/// Only instantiated for the composite benchmark's literal dimensions.
pub trait Batch<const W: usize>: FftScalar {
    fn batch<const D: usize, const INV: bool>(data: &mut [[Complex<Self>; W]; D]);
    fn power<const N: usize, const H: usize, const C: usize, const INV: bool>(
        x: &[Complex<Self>],
        y: &mut [Complex<Self>],
    );
}

// Decimation in time within a batch. Each multiply broadcasts a single
// twiddle to all lanes. Finish each column before replacing its inputs.
#[inline(always)]
fn mixed<
    V: MixedValue<Scalar: FftRoots<D>>,
    const D: usize,
    const INV: bool,
    const P: usize,
    const Q: usize,
>(
    x: &mut [V; D],
) {
    const {
        assert!(P * Q == D);
    }
    let mut rows =
        core::array::from_fn::<_, Q, _>(|j| butterfly::<_, D, INV, P, _>(|i| x[i * Q + j]));
    for u in 0..P {
        for (j, row) in rows.iter_mut().enumerate().skip(1) {
            if u != 0 {
                row[u] = row[u].mul_root(crate::scalar_twiddle::<D, INV, _>(u * j));
            }
        }
        let bins = butterfly::<_, D, INV, Q, _>(|j| rows[j][u]);
        for v in 0..Q {
            x[v * P + u] = bins[v];
        }
    }
}

// Reuse the scalar planner's exact permutation and normalized spectrum.
fn prime<
    V: MixedValue<Scalar: FftRoots<M>>,
    const D: usize,
    const INV: bool,
    const M: usize,
    const P: usize,
    const Q: usize,
>(
    x: &mut [V; D],
) {
    const {
        assert!(D == M + 1 && Rader::<D, INV>::POWERS[1] != 0);
    }
    let powers = &Rader::<D, INV>::POWERS;
    let mut inner = core::array::from_fn(|j| x[powers[j]]);
    mixed::<_, M, false, P, Q>(&mut inner);
    let dc = x[0];
    x[0] = dc.add(inner[0]);
    for (v, w) in inner.iter_mut().zip(&Rader::<D, INV>::NORMALIZED) {
        *v = v.mul_root(Complex::new(
            V::Scalar::from_f64(w.re),
            V::Scalar::from_f64(w.im),
        ));
    }
    mixed::<_, M, true, P, Q>(&mut inner);
    for (j, v) in inner.into_iter().enumerate() {
        x[powers[(M - j) % M]] = dc.add(v);
    }
}

macro_rules! implement {
    ($t:ty) => {
        impl Batch<{ <<$t as FftScalar>::Simd as SimdBackend<$t>>::LANES }> for $t {
            #[inline(never)]
            fn batch<const D: usize, const INV: bool>(
                data: &mut [[Complex<Self>; Self::Simd::LANES]; D],
            ) {
                type Lane = Pack<$t, <$t as FftScalar>::Simd>;
                let mut values: [Lane; D] = core::array::from_fn(|i| {
                    let (re, im) = Self::Simd::split(&data[i]);
                    Pack { re, im }
                });
                // Select before monomorphization, including Rader's D-1 sizes.
                let run = const {
                    let f: fn(&mut [Lane; D]) = match D {
                        27 => mixed::<_, D, INV, 3, 9>,
                        32 => mixed::<_, D, INV, 4, 8>,
                        37 => prime::<_, D, INV, 36, 6, 6>,
                        40 => mixed::<_, D, INV, 5, 8>,
                        45 => mixed::<_, D, INV, 5, 9>,
                        48 => mixed::<_, D, INV, 6, 8>,
                        55 => mixed::<_, D, INV, 5, 11>,
                        63 => mixed::<_, D, INV, 7, 9>,
                        64 => mixed::<_, D, INV, 8, 8>,
                        67 => prime::<_, D, INV, 66, 6, 11>,
                        80 => mixed::<_, D, INV, 8, 10>,
                        100 => mixed::<_, D, INV, 10, 10>,
                        101 => prime::<_, D, INV, 100, 10, 10>,
                        125 => mixed::<_, D, INV, 5, 25>,
                        128 => mixed::<_, D, INV, 8, 16>,
                        _ => |x| *x = butterfly::<_, D, INV, D, _>(|i| x[i]),
                    };
                    f
                };
                run(&mut values);
                for (out, v) in data.iter_mut().zip(values) {
                    Self::Simd::join(v.re, v.im, out);
                }
            }

            fn power<const N: usize, const H: usize, const C: usize, const INV: bool>(
                x: &[Complex<Self>],
                y: &mut [Complex<Self>],
            ) {
                super::passes::<Self, Self::Simd, N, INV, H, C, { Self::Simd::LANES }, H, true>(
                    x.try_into().unwrap(),
                    y.try_into().unwrap(),
                );
            }
        }
    };
}
implement!(f32);
implement!(f64);
