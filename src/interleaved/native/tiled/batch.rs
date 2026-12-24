//! Benchmark entry points for simultaneous independent FFTs in native lanes.
use super::super::MixedValue;
use super::{butterfly, Complex, FftRoots, FftScalar, Pack, SimdBackend, Tile};
use crate::kernels::Rader;

/// Only instantiated for the composite benchmark's literal dimensions.
pub trait Batch<const W: usize>: FftScalar {
    fn batch<const D: usize, const INV: bool>(
        x: &[[Complex<Self>; W]; D],
        y: &mut [[Complex<Self>; W]; D],
    );
    fn power<const N: usize, const H: usize, const C: usize, const INV: bool>(
        x: &[Complex<Self>],
        y: &mut [Complex<Self>],
    );
    /// The first pass of `layout` alone, for timing.
    fn first<const N: usize, const A: usize, const B: usize, const INV: bool>(
        x: &[Complex<Self>],
        y: &mut [Complex<Self>],
    );
    /// The second pass of `layout` alone, for timing.
    fn second<const N: usize, const A: usize, const B: usize, const INV: bool>(
        y: &mut [Complex<Self>],
    );
    /// Two passes with contiguous twiddles, using the output as workspace.
    fn layout<const N: usize, const A: usize, const B: usize, const INV: bool>(
        x: &[Complex<Self>],
        y: &mut [Complex<Self>],
    );
}

/// Where a block reads its inputs and writes its bins. Blocks finish reading
/// before they write, so both ends can share storage. Applying the caller's
/// loads, twiddles and stores here avoids copying each column twice.
trait Port<V> {
    fn read(&self, i: usize) -> V;
    fn write(&mut self, k: usize, v: V);
}

impl<V: Copy, const D: usize> Port<V> for [V; D] {
    #[inline(always)]
    fn read(&self, i: usize) -> V {
        self[i]
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        self[k] = v;
    }
}

/// One D-point transform per SIMD lane. `work` holds values between stages.
trait Block: MixedValue {
    fn block<const D: usize, const INV: bool, IO: Port<Self>>(io: &mut IO, work: &mut [Self; D]);
}

// Twiddles inside a block. Borrow tables only where the scalar is concrete.
// In generic code `&const { TABLE }` is a temporary, and LLVM may copy the
// whole table to the stack on every call.
trait Stages<const D: usize>: FftRoots<D> + 'static {
    fn stage<const S: usize, const R: usize, const INV: bool>() -> &'static [[Complex<Self>; R]; S];
    fn last<const R: usize, const INV: bool>() -> &'static [[Complex<Self>; R]; D];
}

// Rows u of w^(u * j) for a stage that joins R transforms of length S.
struct Roots<T, const D: usize, const S: usize, const R: usize, const INV: bool>(
    core::marker::PhantomData<T>,
);
impl<T: FftRoots<D>, const D: usize, const S: usize, const R: usize, const INV: bool>
    Roots<T, D, S, R, INV>
{
    const TABLE: [[Complex<T>; R]; S] = {
        let mut table = [[T::VALUES[0]; R]; S];
        let mut u = 0;
        while u < S {
            let mut j = 0;
            while j < R {
                let k = u * j * (D / (S * R));
                table[u][j] = T::VALUES[if INV { k } else { (D - k) % D }];
                j += 1;
            }
            u += 1;
        }
        table
    };
}

// Join R transforms of length S at bin u. Bin zero needs no twiddles.
#[inline(always)]
fn join<
    V: MixedValue<Scalar: Stages<D>>,
    const D: usize,
    const INV: bool,
    const S: usize,
    const R: usize,
>(
    u: usize,
    read: impl Fn(usize) -> V,
) -> [V; R] {
    if u == 0 {
        return butterfly::<_, D, INV, R, _>(read);
    }
    let table = V::Scalar::stage::<S, R, INV>();
    let roots = &table[u];
    butterfly::<_, D, INV, R, _>(
        #[inline(always)]
        |j| {
            let x = read(j);
            if j == 0 {
                x
            } else {
                x.mul_root(roots[j])
            }
        },
    )
}

#[inline(always)]
fn one<V: MixedValue<Scalar: Stages<D>>, const D: usize, const INV: bool>(io: &mut impl Port<V>) {
    let bins = butterfly::<_, D, INV, D, _>(
        #[inline(always)]
        |i| io.read(i),
    );
    for (k, v) in bins.into_iter().enumerate() {
        io.write(k, v);
    }
}

/// Decimation in time with D = P * Q.
#[inline(always)]
fn two<
    V: MixedValue<Scalar: Stages<D>>,
    const D: usize,
    const INV: bool,
    const P: usize,
    const Q: usize,
>(
    io: &mut impl Port<V>,
    work: &mut [V; D],
) {
    const { assert!(P * Q == D) }
    let rows = work.as_chunks_mut::<P>().0;
    for (j, row) in rows.iter_mut().enumerate() {
        *row = butterfly::<_, D, INV, P, _>(
            #[inline(always)]
            |i| io.read(i * Q + j),
        );
    }
    // Each bin u takes one value from every row.
    #[allow(clippy::needless_range_loop)]
    for u in 0..P {
        let bins = join::<_, D, INV, P, Q>(
            u,
            #[inline(always)]
            |j| rows[j][u],
        );
        for (v, x) in bins.into_iter().enumerate() {
            io.write(v * P + u, x);
        }
    }
}

/// Decimation in time with D = P * Q * R.
#[inline(always)]
fn three<
    V: MixedValue<Scalar: Stages<D>>,
    const D: usize,
    const INV: bool,
    const P: usize,
    const Q: usize,
    const R: usize,
>(
    io: &mut impl Port<V>,
    work: &mut [V; D],
) {
    const { assert!(P * Q * R == D) }
    let rows = work.as_chunks_mut::<P>().0;
    for (j, row) in rows.iter_mut().enumerate() {
        *row = butterfly::<_, D, INV, P, _>(
            #[inline(always)]
            |i| io.read(i * Q * R + j),
        );
    }
    for r in 0..R {
        for u in 0..P {
            let bins = join::<_, D, INV, P, Q>(
                u,
                #[inline(always)]
                |q| rows[q * R + r][u],
            );
            for (v, x) in bins.into_iter().enumerate() {
                rows[v * R + r][u] = x;
            }
        }
    }
    for w in 0..P * Q {
        let (v, u) = (w / P, w % P);
        let bins = match w {
            0 => butterfly::<_, D, INV, R, _>(
                #[inline(always)]
                |r| rows[r][0],
            ),
            _ => {
                let table = V::Scalar::last::<R, INV>();
                let roots = &table[w];
                butterfly::<_, D, INV, R, _>(
                    #[inline(always)]
                    |r| {
                        let x = rows[v * R + r][u];
                        if r == 0 {
                            x
                        } else {
                            x.mul_root(roots[r])
                        }
                    },
                )
            }
        };
        for (s, x) in bins.into_iter().enumerate() {
            io.write(s * P * Q + w, x);
        }
    }
}

// The last stage of three. Only the first D / R rows are used.
struct Wide<T, const D: usize, const R: usize, const INV: bool>(core::marker::PhantomData<T>);
impl<T: FftRoots<D>, const D: usize, const R: usize, const INV: bool> Wide<T, D, R, INV> {
    const TABLE: [[Complex<T>; R]; D] = {
        let mut table = [[T::VALUES[0]; R]; D];
        let mut u = 0;
        while u < D / R {
            let mut j = 0;
            while j < R {
                table[u][j] = T::VALUES[if INV { u * j } else { (D - u * j) % D }];
                j += 1;
            }
            u += 1;
        }
        table
    };
}

// Read Rader's inputs in the scalar planner's order and keep its bins.
struct Permuted<'a, IO, V, const M: usize> {
    outer: &'a IO,
    powers: &'a [usize; M],
    inner: [V; M],
}
impl<V: Copy, IO: Port<V>, const M: usize> Port<V> for Permuted<'_, IO, V, M> {
    #[inline(always)]
    fn read(&self, i: usize) -> V {
        self.outer.read(self.powers[i])
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        self.inner[k] = v;
    }
}

// Reuse the scalar planner's exact permutation and normalized spectrum.
#[inline(always)]
fn prime<
    V: MixedValue<Scalar: Stages<M>>,
    const D: usize,
    const INV: bool,
    const M: usize,
    const P: usize,
    const Q: usize,
>(
    io: &mut impl Port<V>,
    work: &mut [V; D],
) {
    const {
        assert!(D == M + 1 && Rader::<D, INV>::POWERS[1] != 0);
    }
    let work = work.first_chunk_mut::<M>().unwrap();
    let powers = Rader::<D, INV>::POWERS.first_chunk::<M>().unwrap();
    let dc = io.read(0);
    let mut port = Permuted {
        outer: &*io,
        powers,
        inner: *work,
    };
    two::<_, M, false, P, Q>(&mut port, work);
    let mut inner = port.inner;
    let sum = dc.add(inner[0]);
    for (v, w) in inner.iter_mut().zip(&Rader::<D, INV>::NORMALIZED) {
        *v = v.mul_root(Complex::new(
            V::Scalar::from_f64(w.re),
            V::Scalar::from_f64(w.im),
        ));
    }
    two::<_, M, true, P, Q>(&mut inner, work);
    io.write(0, sum);
    for (j, v) in inner.into_iter().enumerate() {
        io.write(powers[(M - j) % M], dc.add(v));
    }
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

struct Rows<'a, T: FftScalar, S: SimdBackend<T>, const W: usize, const A: usize, const B: usize> {
    input: &'a [[Complex<T>; B]; A],
    base: usize,
    column: [Pack<T, S>; A],
}
impl<T: FftScalar, S: Tile<T, W>, const W: usize, const A: usize, const B: usize> Port<Pack<T, S>>
    for Rows<'_, T, S, W, A, B>
{
    #[inline(always)]
    fn read(&self, i: usize) -> Pack<T, S> {
        let (re, im) = S::split_lanes(self.input[i][self.base..].first_chunk().unwrap());
        Pack { re, im }
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: Pack<T, S>) {
        self.column[k] = v;
    }
}

/// Transform B columns of length A and store each transposed W-by-W tile.
#[inline(never)]
fn first<
    T: FftScalar,
    S: Tile<T, W>,
    const W: usize,
    const A: usize,
    const B: usize,
    const INV: bool,
>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) where
    Pack<T, S>: Block,
{
    const { assert!(B >= W) }
    let input: &[[_; B]; A] = input.as_chunks().0.try_into().unwrap();
    let output: &mut [[_; A]; B] = output.as_chunks_mut().0.try_into().unwrap();
    let zero = S::splat(T::zero());
    let zero = [Pack::<T, S> { re: zero, im: zero }; A];
    let mut work = zero;
    let mut port = Rows {
        input,
        base: 0,
        column: zero,
    };
    for base in (0..B).step_by(W) {
        // The input is immutable, so the last group can repeat columns.
        let base = base.min(B - W);
        port.base = base;
        Pack::block::<A, INV, _>(&mut port, &mut work);
        let output: &mut [[_; A]; W] = output[base..].first_chunk_mut().unwrap();
        let (tiles, rest) = port.column.as_chunks::<W>();
        for (tile, rows) in tiles.iter().enumerate() {
            let re = S::transpose_from(core::array::from_fn(|k| &rows[S::ORDER[k]].re));
            let im = S::transpose_from(core::array::from_fn(|k| &rows[S::ORDER[k]].im));
            for lane in 0..W {
                let dest = output[S::ORDER[lane]].as_chunks_mut::<W>().0;
                let (re, im) = (re[lane], im[lane]);
                put::<T, S, W>(&mut dest[tile], Pack { re, im });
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
                output[S::ORDER[lane]][A / W * W..].copy_from_slice(&row[..A % W]);
            }
        }
    }
}

// Order twiddles as the second pass reads them, W lanes at a time. The tail
// table covers a partial last group, with unit twiddles in its unused lanes.
// Vector loads that straddle cache lines are slow on x86, so align the table.
#[repr(C, align(64))]
struct Twiddles<T, S, const W: usize, const N: usize, const B: usize> {
    lanes: core::marker::PhantomData<S>,
    re: [T; N],
    im: [T; N],
    tail_re: [[T; W]; B],
    tail_im: [[T; W]; B],
}

impl<T: FftRoots<N>, S: Tile<T, W>, const W: usize, const N: usize, const B: usize>
    Twiddles<T, S, W, N, B>
{
    const TABLE: Self = {
        let mut table = Self {
            lanes: core::marker::PhantomData,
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
                    let u = u / W * W + S::ORDER[u % W];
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

// W adjacent columns starting at `base`, twiddled as they are read.
struct Columns<'a, T, const W: usize, const A: usize, const B: usize, const INV: bool> {
    output: &'a mut [[Complex<T>; A]; B],
    base: usize,
    cos: &'a [[T; W]; B],
    sin: &'a [[T; W]; B],
}
impl<
        T: FftScalar,
        S: Tile<T, W>,
        const W: usize,
        const A: usize,
        const B: usize,
        const INV: bool,
    > Port<Pack<T, S>> for Columns<'_, T, W, A, B, INV>
{
    #[inline(always)]
    fn read(&self, j: usize) -> Pack<T, S> {
        let x = get::<T, S, W>(self.output[j][self.base..].first_chunk().unwrap());
        rotate::<T, S, W, INV>(x, &self.cos[j], &self.sin[j])
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: Pack<T, S>) {
        let dest = self.output[k][self.base..].first_chunk_mut();
        S::join_lanes(v.re, v.im, dest.unwrap());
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
    table: &Twiddles<T, S, W, N, B>,
) where
    Pack<T, S>: Block,
{
    let output: &mut [[_; A]; B] = output.as_chunks_mut().0.try_into().unwrap();
    let zero = S::splat(T::zero());
    let mut work = [Pack::<T, S> { re: zero, im: zero }; B];
    let full = A / W * W;
    fn groups<T, const W: usize, const B: usize>(table: &[T]) -> &[[[T; W]; B]] {
        table.as_chunks::<W>().0.as_chunks::<B>().0
    }
    let (cos, sin) = (groups::<T, W, B>(&table.re), groups::<T, W, B>(&table.im));
    for (base, (cos, sin)) in (0..full).step_by(W).zip(cos.iter().zip(sin)) {
        let mut port = Columns::<T, W, A, B, INV> {
            output: &mut *output,
            base,
            cos,
            sin,
        };
        Pack::<T, S>::block::<B, INV, _>(&mut port, &mut work);
    }
    if full < A {
        // Earlier groups are already overwritten, so pad instead of overlapping.
        let mut row = [Complex::new(T::zero(), T::zero()); W];
        let mut column = work;
        for (j, v) in column.iter_mut().enumerate() {
            row[..A % W].copy_from_slice(&output[j][full..]);
            let (re, im) = S::split(&row);
            *v = rotate::<T, S, W, INV>(Pack { re, im }, &table.tail_re[j], &table.tail_im[j]);
        }
        Pack::block::<B, INV, _>(&mut column, &mut work);
        for (v, x) in column.iter().enumerate() {
            S::join(x.re, x.im, &mut row);
            output[v][full..].copy_from_slice(&row[..A % W]);
        }
    }
}

struct Interleaved<'a, T, const W: usize, const D: usize>(
    &'a [[Complex<T>; W]; D],
    &'a mut [[Complex<T>; W]; D],
);
impl<T: FftScalar, S: Tile<T, W>, const W: usize, const D: usize> Port<Pack<T, S>>
    for Interleaved<'_, T, W, D>
{
    #[inline(always)]
    fn read(&self, i: usize) -> Pack<T, S> {
        let (re, im) = S::split_lanes(&self.0[i]);
        Pack { re, im }
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: Pack<T, S>) {
        S::join_lanes(v.re, v.im, &mut self.1[k]);
    }
}

macro_rules! implement {
    ($t:ty) => {
        // Select before monomorphization, including Rader's D-1 sizes. The
        // scalar is concrete, since Rader needs root tables of several lengths.
        impl Block for Pack<$t, <$t as FftScalar>::Simd> {
            #[inline(always)]
            fn block<const D: usize, const INV: bool, IO: Port<Self>>(
                io: &mut IO,
                work: &mut [Self; D],
            ) {
                let run = const {
                    let f: fn(&mut IO, &mut [Self; D]) = match D {
                        // With 16 registers, finish on a small twiddled radix.
                        15 if cfg!(target_arch = "aarch64") => two::<_, D, INV, 3, 5>,
                        15 => two::<_, D, INV, 5, 3>,
                        16 => two::<_, D, INV, 2, 8>,
                        27 => two::<_, D, INV, 3, 9>,
                        32 if cfg!(target_arch = "aarch64") => two::<_, D, INV, 4, 8>,
                        32 => two::<_, D, INV, 8, 4>,
                        37 => prime::<_, D, INV, 36, 6, 6>,
                        40 => two::<_, D, INV, 5, 8>,
                        45 => two::<_, D, INV, 5, 9>,
                        48 => two::<_, D, INV, 12, 4>,
                        55 => two::<_, D, INV, 5, 11>,
                        63 => two::<_, D, INV, 7, 9>,
                        64 if cfg!(target_arch = "aarch64") => two::<_, D, INV, 8, 8>,
                        64 => three::<_, D, INV, 4, 4, 4>,
                        67 => prime::<_, D, INV, 66, 6, 11>,
                        80 => two::<_, D, INV, 8, 10>,
                        100 => two::<_, D, INV, 10, 10>,
                        101 => prime::<_, D, INV, 100, 10, 10>,
                        125 => two::<_, D, INV, 5, 25>,
                        128 => three::<_, D, INV, 8, 4, 4>,
                        _ => |io, _| one::<_, D, INV>(io),
                    };
                    f
                };
                run(io, work)
            }
        }

        impl<const D: usize> Stages<D> for $t {
            #[inline(always)]
            fn stage<const S: usize, const R: usize, const INV: bool>(
            ) -> &'static [[Complex<Self>; R]; S] {
                const { &Roots::<$t, D, S, R, INV>::TABLE }
            }
            #[inline(always)]
            fn last<const R: usize, const INV: bool>() -> &'static [[Complex<Self>; R]; D] {
                const { &Wide::<$t, D, R, INV>::TABLE }
            }
        }

        impl Batch<{ <<$t as FftScalar>::Simd as SimdBackend<$t>>::LANES }> for $t {
            #[inline(never)]
            fn batch<const D: usize, const INV: bool>(
                x: &[[Complex<Self>; Self::Simd::LANES]; D],
                y: &mut [[Complex<Self>; Self::Simd::LANES]; D],
            ) {
                let zero = Self::Simd::splat(0.0);
                let mut work = [Pack::<$t, Self::Simd> { re: zero, im: zero }; D];
                Pack::block::<D, INV, _>(&mut Interleaved(x, y), &mut work);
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

            fn first<const N: usize, const A: usize, const B: usize, const INV: bool>(
                x: &[Complex<Self>],
                y: &mut [Complex<Self>],
            ) {
                const { assert!(A * B == N) }
                assert!(x.len() == N && y.len() == N);
                const W: usize = <<$t as FftScalar>::Simd as SimdBackend<$t>>::LANES;
                first::<_, Self::Simd, W, A, B, INV>(x, y);
            }

            fn second<const N: usize, const A: usize, const B: usize, const INV: bool>(
                y: &mut [Complex<Self>],
            ) {
                const { assert!(A * B == N) }
                assert!(y.len() == N);
                const W: usize = <<$t as FftScalar>::Simd as SimdBackend<$t>>::LANES;
                second::<_, Self::Simd, W, N, A, B, INV>(y, const { &Twiddles::TABLE });
            }

            fn layout<const N: usize, const A: usize, const B: usize, const INV: bool>(
                x: &[Complex<Self>],
                y: &mut [Complex<Self>],
            ) {
                const W: usize = <<$t as FftScalar>::Simd as SimdBackend<$t>>::LANES;
                <Self as Batch<W>>::first::<N, A, B, INV>(x, y);
                second::<_, Self::Simd, W, N, A, B, INV>(y, const { &Twiddles::TABLE });
            }
        }
    };
}
implement!(f32);
implement!(f64);
