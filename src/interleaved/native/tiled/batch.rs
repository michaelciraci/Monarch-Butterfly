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
    /// Two passes with contiguous twiddles, using the output as workspace.
    fn layout<const N: usize, const A: usize, const B: usize, const INV: bool>(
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

// Select before monomorphization, including Rader's D-1 sizes. A macro keeps
// the scalar concrete, since Rader needs root tables of several lengths.
macro_rules! leaf {
    ($values:expr, $d:ident, $inv:ident, $lane:ty) => {{
        let run = const {
            let f: fn(&mut [$lane; $d]) = match $d {
                27 => mixed::<_, $d, $inv, 3, 9>,
                32 => mixed::<_, $d, $inv, 4, 8>,
                37 => prime::<_, $d, $inv, 36, 6, 6>,
                40 => mixed::<_, $d, $inv, 5, 8>,
                45 => mixed::<_, $d, $inv, 5, 9>,
                48 => mixed::<_, $d, $inv, 6, 8>,
                55 => mixed::<_, $d, $inv, 5, 11>,
                63 => mixed::<_, $d, $inv, 7, 9>,
                64 => mixed::<_, $d, $inv, 8, 8>,
                67 => prime::<_, $d, $inv, 66, 6, 11>,
                80 => mixed::<_, $d, $inv, 8, 10>,
                100 => mixed::<_, $d, $inv, 10, 10>,
                101 => prime::<_, $d, $inv, 100, 10, 10>,
                125 => mixed::<_, $d, $inv, 5, 25>,
                128 => mixed::<_, $d, $inv, 8, 16>,
                _ => |x| *x = butterfly::<_, $d, $inv, $d, _>(|i| x[i]),
            };
            f
        };
        run($values)
    }};
}

// Between passes, each full group of W complex slots in the output holds W
// real values followed by W imaginary values. A partial group stays interleaved.
#[inline(always)]
fn put<T: FftScalar, S: SimdBackend<T>, const W: usize>(
    out: &mut [Complex<T>; W],
    value: Pack<T, S>,
) {
    const { assert!(S::LANES == W) }
    let ptr = out.as_mut_ptr().cast::<T>();
    // SAFETY: Complex<T> is a repr(C) pair, so the array holds 2W scalars.
    unsafe {
        S::store(ptr, value.re);
        S::store(ptr.add(W), value.im);
    }
}

#[inline(always)]
fn get<T: FftScalar, S: SimdBackend<T>, const W: usize>(x: &[Complex<T>; W]) -> Pack<T, S> {
    const { assert!(S::LANES == W) }
    let ptr = x.as_ptr().cast::<T>();
    // SAFETY: Complex<T> is a repr(C) pair, so the array holds 2W scalars.
    unsafe {
        Pack {
            re: S::load(ptr),
            im: S::load(ptr.add(W)),
        }
    }
}

/// Transform B columns of length A and store each transposed W-by-W tile.
#[inline(never)]
fn first<T: FftScalar, S: Tile<T, W>, const W: usize, const A: usize, const B: usize>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
    leaf: impl Fn(&mut [Pack<T, S>; A]),
) {
    const { assert!(B >= W) }
    let zero = S::splat(T::zero());
    let mut column = [Pack::<T, S> { re: zero, im: zero }; A];
    for base in (0..B).step_by(W) {
        // The input is immutable, so the last group can repeat columns.
        let base = base.min(B - W);
        for (i, v) in column.iter_mut().enumerate() {
            let (re, im) = S::split(input[i * B + base..].first_chunk().unwrap());
            *v = Pack { re, im };
        }
        leaf(&mut column);
        let (tiles, rest) = column.as_chunks::<W>();
        for (tile, rows) in tiles.iter().enumerate() {
            let re = S::transpose(rows.map(|v| v.re));
            let im = S::transpose(rows.map(|v| v.im));
            for lane in 0..W {
                let dest = output[(base + lane) * A + tile * W..].first_chunk_mut();
                put::<T, S, W>(
                    dest.unwrap(),
                    Pack {
                        re: re[lane],
                        im: im[lane],
                    },
                );
            }
        }
        if !rest.is_empty() {
            // Repeat a row in the unused lanes, which are never stored.
            let rows: [_; W] = core::array::from_fn(|k| rest[k.min(rest.len() - 1)]);
            let re = S::transpose(rows.map(|v| v.re));
            let im = S::transpose(rows.map(|v| v.im));
            for lane in 0..W {
                let mut row = [Complex::new(T::zero(), T::zero()); W];
                S::join(re[lane], im[lane], &mut row);
                let end = (base + lane + 1) * A;
                output[end - A % W..end].copy_from_slice(&row[..A % W]);
            }
        }
    }
}

// Order twiddles as the second pass reads them, W lanes at a time. The tail
// table covers a partial last group, with unit twiddles in its unused lanes.
struct Twiddles<T, const W: usize, const N: usize, const B: usize> {
    re: [T; N],
    im: [T; N],
    tail_re: [[T; W]; B],
    tail_im: [[T; W]; B],
}

impl<T: FftRoots<N>, const W: usize, const N: usize, const B: usize> Twiddles<T, W, N, B> {
    const TABLE: Self = {
        let mut table = Self {
            re: [T::ROOT_RE[0]; N],
            im: [T::ROOT_IM[0]; N],
            tail_re: [[T::ROOT_RE[0]; W]; B],
            tail_im: [[T::ROOT_IM[0]; W]; B],
        };
        let a = N / B;
        let full = a / W * W;
        let mut u = 0;
        while u < a {
            let mut j = 0;
            while j < B {
                if u < full {
                    let i = (u / W * B + j) * W + u % W;
                    table.re[i] = T::ROOT_RE[u * j];
                    table.im[i] = T::ROOT_IM[u * j];
                } else {
                    table.tail_re[j][u - full] = T::ROOT_RE[u * j];
                    table.tail_im[j][u - full] = T::ROOT_IM[u * j];
                }
                j += 1;
            }
            u += 1;
        }
        table
    };
}

#[inline(always)]
fn rotate<T: FftScalar, S: SimdBackend<T>, const W: usize, const INV: bool>(
    x: Pack<T, S>,
    cos: &[T; W],
    sin: &[T; W],
) -> Pack<T, S> {
    const { assert!(S::LANES == W) }
    // SAFETY: Both arrays hold W initialized scalars.
    let (c, s) = unsafe { (S::load(cos.as_ptr()), S::load(sin.as_ptr())) };
    let neg = S::sub(S::splat(-T::zero()), s);
    let (minus, plus) = if INV { (neg, s) } else { (s, neg) };
    Pack {
        re: S::mul_add(x.re, c, S::mul(x.im, minus)),
        im: S::mul_add(x.im, c, S::mul(x.re, plus)),
    }
}

/// Twiddle and transform W adjacent columns at a time, in place.
#[inline(never)]
fn second<
    T: FftRoots<N>,
    S: Tile<T, W>,
    const W: usize,
    const N: usize,
    const A: usize,
    const B: usize,
    const INV: bool,
>(
    output: &mut [Complex<T>],
    leaf: impl Fn(&mut [Pack<T, S>; B]),
) {
    let table = &const { Twiddles::<T, W, N, B>::TABLE };
    let zero = S::splat(T::zero());
    let mut column = [Pack::<T, S> { re: zero, im: zero }; B];
    let full = A / W * W;
    for (group, base) in (0..full).step_by(W).enumerate() {
        let cos = table.re[group * B * W..][..B * W].as_chunks::<W>().0;
        let sin = table.im[group * B * W..][..B * W].as_chunks::<W>().0;
        for (j, v) in column.iter_mut().enumerate() {
            let x = get::<T, S, W>(output[j * A + base..].first_chunk().unwrap());
            *v = rotate::<T, S, W, INV>(x, &cos[j], &sin[j]);
        }
        leaf(&mut column);
        for (v, x) in column.iter().enumerate() {
            let dest = output[v * A + base..].first_chunk_mut();
            S::join(x.re, x.im, dest.unwrap());
        }
    }
    if full < A {
        // Earlier groups are already overwritten, so pad instead of overlapping.
        let mut row = [Complex::new(T::zero(), T::zero()); W];
        for (j, v) in column.iter_mut().enumerate() {
            row[..A % W].copy_from_slice(&output[j * A + full..][..A % W]);
            let (re, im) = S::split(&row);
            *v = rotate::<T, S, W, INV>(Pack { re, im }, &table.tail_re[j], &table.tail_im[j]);
        }
        leaf(&mut column);
        for (v, x) in column.iter().enumerate() {
            S::join(x.re, x.im, &mut row);
            output[v * A + full..][..A % W].copy_from_slice(&row[..A % W]);
        }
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
                leaf!(&mut values, D, INV, Lane);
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

            fn layout<const N: usize, const A: usize, const B: usize, const INV: bool>(
                x: &[Complex<Self>],
                y: &mut [Complex<Self>],
            ) {
                const { assert!(A * B == N) }
                assert!(x.len() == N && y.len() == N);
                const W: usize = <<$t as FftScalar>::Simd as SimdBackend<$t>>::LANES;
                type Native = Pack<$t, <$t as FftScalar>::Simd>;
                first::<_, Self::Simd, W, A, B>(x, y, |v| leaf!(v, A, INV, Native));
                second::<_, Self::Simd, W, N, A, B, INV>(y, |v| leaf!(v, B, INV, Native));
            }
        }
    };
}
implement!(f32);
implement!(f64);
