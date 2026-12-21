//! Two passes down the columns of a matrix, with one transpose in between.
//! Each row holds four interleaved complex numbers, one AVX register for
//! f32 or two for f64. The same layout works with smaller vector widths.
use super::{scalar_twiddle, Complex, FftRoots, FftScalar, SimdBackend};
use core::array::from_fn;

mod mixed;
#[cfg(feature = "planner-audit-padded")]
pub(crate) mod padded;
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
pub(crate) use mixed::composite;
pub(crate) use mixed::fused;
#[cfg(feature = "plan-lab")]
pub(super) use mixed::lab_kernel;
#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
pub(crate) mod native;

// A single transform can reuse a row butterfly. Every lane is identical,
// so the optimizer can discard all but the first result.
#[inline(always)]
pub(super) fn direct<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let bins = mixed::butterfly::<_, N, INVERSE, N, _>(|i| Row([input[i]; 4]));
    *output = bins.map(|row| row.0[0]);
}

pub(super) const fn supports(n: usize) -> bool {
    matches!(n, 8 | 16 | 32 | 64 | 128) || mixed::supports(n)
}

#[inline(always)]
pub(super) fn apply<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const RADER_INNER: bool,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    if (N == 16 && T::try_tiles::<INVERSE, 4, 4>(input, output))
        || (N == 64 && T::try_tiles::<INVERSE, 8, 8>(input, output))
    {
        return;
    }
    *output = match N {
        16 | 64 => square::<_, N, INVERSE>(input),
        32 | 128 => rectangle::<_, N, INVERSE>(input),
        8 => two_by_four::<_, N, INVERSE>(input),
        _ if const { mixed::supports(N) } => {
            return mixed::apply::<_, N, INVERSE, RADER_INNER>(input, output)
        }
        _ => unreachable!("unsupported interleaved length"),
    };
}

type Vector<T> = <<T as FftScalar>::Simd as SimdBackend<T>>::Vector;

#[derive(Clone, Copy)]
struct Row<T>([Complex<T>; 4]);

impl<T: FftScalar> Row<T> {
    #[inline(always)]
    fn scale(self) -> Self {
        self.scaled(T::FRAC_1_SQRT_2())
    }

    #[inline(always)]
    fn twiddle<const N: usize, const INVERSE: bool>(self, row: usize, start: usize) -> Self
    where
        T: FftRoots<N>,
    {
        if row == 0 {
            return self;
        }
        let roots: [_; 4] = from_fn(|i| scalar_twiddle::<N, INVERSE, T>(row * (start + i)));
        self.mul_roots(roots)
    }
    #[inline(always)]
    fn combine<const K: usize>(rows: [Self; K], op: impl Fn([Vector<T>; K]) -> Vector<T>) -> Self {
        let mut out = rows[0];
        let lanes = T::Simd::LANES;
        assert!(lanes > 0 && 8 % lanes == 0);
        let mut i = 0;
        while i < 8 {
            // SAFETY: Complex<T> is a repr(C) pair. Each of these arrays
            // contains eight scalars and the width divides eight exactly.
            unsafe {
                let inputs = from_fn(|j| T::Simd::load(rows[j].0.as_ptr().cast::<T>().add(i)));
                T::Simd::store(out.0.as_mut_ptr().cast::<T>().add(i), op(inputs));
            }
            i += lanes;
        }
        out
    }

    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        Self::combine([self, rhs], |[a, b]| T::Simd::add(a, b))
    }

    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        Self::combine([self, rhs], |[a, b]| T::Simd::sub(a, b))
    }

    #[inline(always)]
    fn turn<const INVERSE: bool>(self) -> Self {
        Self(T::Simd::rotate4::<INVERSE>(self.0))
    }

    #[inline(always)]
    fn transpose(rows: [[Complex<T>; 4]; 4]) -> [Self; 4] {
        T::Simd::transpose4(rows).map(Row)
    }

    #[inline(always)]
    fn scaled(self, factor: T) -> Self {
        Self::combine([self], |[a]| T::Simd::mul(a, T::Simd::splat(factor)))
    }

    #[inline(always)]
    fn mul_add(self, factor: T, acc: Self) -> Self {
        Self::combine([self, acc], |[x, y]| {
            T::Simd::mul_add(x, T::Simd::splat(factor), y)
        })
    }

    #[inline(always)]
    fn mul_roots(self, roots: [Complex<T>; 4]) -> Self {
        let re = Self(roots.map(|w| Complex::new(w.re, w.re)));
        let im = Self(roots.map(|w| Complex::new(-w.im, w.im)));
        let swapped = Self(self.0.map(|x| Complex::new(x.im, x.re)));
        Self::combine([self, re, swapped, im], |[a, r, b, i]| {
            T::Simd::mul_add(a, r, T::Simd::mul(b, i))
        })
    }
}

// Rader's inner length is even but may end in a half row. Keep the
// spectral product on the same SIMD backend even with no_std math.
#[inline(always)]
pub(super) fn multiply_spectrum<T: FftScalar, K: Copy>(
    spectrum: &mut [Complex<T>],
    kernel: &[Complex<K>],
    convert: impl Fn(K) -> T,
) {
    for (xs, ks) in spectrum.chunks_mut(4).zip(kernel.chunks(4)) {
        let values = Row(from_fn(|i| xs[i % xs.len()]));
        let roots = from_fn(|i| {
            let k = ks[i % ks.len()];
            Complex::new(convert(k.re), convert(k.im))
        });
        xs.copy_from_slice(&values.mul_roots(roots).0[..xs.len()]);
    }
}

// The two four-point transforms fit side by side. Pair each even bin
// with its odd neighbor so the last add/sub produces contiguous outputs.
#[inline(always)]
fn two_by_four<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    let a = Row(from_fn(|i| input[i]));
    let b = Row(from_fn(|i| input[i + 4]));
    let even = a.add(b).0;
    let odd = a.sub(b).twiddle::<N, INVERSE>(1, 0).0;
    let pair = |i: usize| Row([even[i], odd[i], even[i + 1], odd[i + 1]]);
    let (x, y) = (pair(0), pair(2));
    let [a, b, c, d] = x.add(y).0;
    let diff = x.sub(y);
    let [e, f, _, _] = diff.0;
    let [_, _, g, h] = diff.turn::<INVERSE>().0;
    let lo = Row([a, b, e, f]);
    let hi = Row([c, d, g, h]);
    *[lo.add(hi).0, lo.sub(hi).0]
        .as_flattened()
        .first_chunk::<N>()
        .unwrap()
}

// Share the same butterfly between groups of lanes and individual columns.
trait ButterflyValue: Copy {
    fn add(self, rhs: Self) -> Self;
    fn sub(self, rhs: Self) -> Self;
    fn turn<const INVERSE: bool>(self) -> Self;
    fn scale(self) -> Self;
}

impl<T: FftScalar> ButterflyValue for Row<T> {
    #[inline(always)]
    fn add(self, rhs: Self) -> Self {
        self.add(rhs)
    }
    #[inline(always)]
    fn sub(self, rhs: Self) -> Self {
        self.sub(rhs)
    }
    #[inline(always)]
    fn turn<const INVERSE: bool>(self) -> Self {
        self.turn::<INVERSE>()
    }
    #[inline(always)]
    fn scale(self) -> Self {
        self.scale()
    }
}

#[inline(always)]
fn four<V: ButterflyValue, const INVERSE: bool>([a, b, c, d]: [V; 4]) -> [V; 4] {
    let even = a.add(c);
    let odd = b.add(d);
    let diff = a.sub(c);
    let rotated = b.sub(d).turn::<INVERSE>();
    [
        even.add(odd),
        diff.add(rotated),
        even.sub(odd),
        diff.sub(rotated),
    ]
}

#[inline(always)]
fn eight<V: ButterflyValue, const INVERSE: bool>([a, b, c, d, e, f, g, h]: [V; 8]) -> [V; 8] {
    let even = four::<_, INVERSE>([a, c, e, g]);
    let [e, f, g, h] = four::<_, INVERSE>([b, d, f, h]);
    let [a, b, c, d] = even;
    let f = f.add(f.turn::<INVERSE>()).scale();
    let g = g.turn::<INVERSE>();
    let h = h.turn::<INVERSE>().sub(h).scale();
    [
        a.add(e),
        b.add(f),
        c.add(g),
        d.add(h),
        a.sub(e),
        b.sub(f),
        c.sub(g),
        d.sub(h),
    ]
}

#[inline(always)]
fn tile<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    rows: [Row<T>; 4],
    base: usize,
    start: usize,
) -> [Row<T>; 4] {
    let at = |i: usize| rows[i].twiddle::<N, INVERSE>(base + i, start).0;
    Row::transpose([at(0), at(1), at(2), at(3)])
}

#[inline(always)]
fn columns<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    start: usize,
) -> [[Row<T>; 4]; 2] {
    // Spell out the eight loads so the optimizer sees fixed offsets
    // and keeps the first pass and both transposes in the same function.
    let at = |i: usize| Row(from_fn(|j| input[(N / 8) * i + start + j]));
    let [a, b, c, d, e, f, g, h] =
        eight::<_, INVERSE>([at(0), at(1), at(2), at(3), at(4), at(5), at(6), at(7)]);
    [
        tile::<_, N, INVERSE>([a, b, c, d], 0, start),
        tile::<_, N, INVERSE>([e, f, g, h], 4, start),
    ]
}

#[inline(always)]
fn square<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    let load = |i: usize| Row(from_fn(|j| input[i + j]));
    if N == 16 {
        let first = four::<_, INVERSE>(from_fn(|i| load(4 * i)));
        let mid = tile::<_, N, INVERSE>(first, 0, 0);
        let out = four::<_, INVERSE>(mid);
        return from_fn(|i| out[i / 4].0[i % 4]);
    }
    assert_eq!(N, 64);
    // Each group of four columns contributes one tile to each half of
    // the transposed matrix. The second pass writes natural frequency order.
    let left = columns::<_, N, INVERSE>(input, 0);
    let right = columns::<_, N, INVERSE>(input, 4);
    let finish = |i: usize| {
        let [a, b, c, d] = left[i];
        let [e, f, g, h] = right[i];
        eight::<_, INVERSE>([a, b, c, d, e, f, g, h])
    };
    let lo = finish(0);
    let hi = finish(1);
    let rows: [_; 8] = from_fn(|i| [lo[i].0, hi[i].0]);
    *rows
        .as_flattened()
        .as_flattened()
        .first_chunk::<N>()
        .unwrap()
}

// A 16-point column transform by decimation in frequency. The sums
// produce even bins and the rotated differences produce odd bins.
#[inline(always)]
fn sixteen<V: mixed::MixedValue<Scalar: FftRoots<N>>, const N: usize, const INVERSE: bool>(
    [a, b, c, d]: [[V; 4]; 4],
) -> [[V; 8]; 2] {
    let first = |i: usize| if i < 4 { a[i] } else { b[i - 4] };
    let last = |i: usize| if i < 4 { c[i] } else { d[i - 4] };
    let sum = |i| first(i).add(last(i));
    let diff = |i| {
        let x = first(i).sub(last(i));
        match i {
            0 => x,
            2 => x.add(x.turn::<INVERSE>()).scale(),
            4 => x.turn::<INVERSE>(),
            6 => x.turn::<INVERSE>().sub(x).scale(),
            _ => x.mul_root(scalar_twiddle::<N, INVERSE, V::Scalar>(i * (N / 16))),
        }
    };
    [
        eight::<_, INVERSE>([
            sum(0),
            sum(1),
            sum(2),
            sum(3),
            sum(4),
            sum(5),
            sum(6),
            sum(7),
        ]),
        eight::<_, INVERSE>([
            diff(0),
            diff(1),
            diff(2),
            diff(3),
            diff(4),
            diff(5),
            diff(6),
            diff(7),
        ]),
    ]
}

#[inline(always)]
fn rectangle<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    assert!(matches!(N, 32 | 128));
    let a = columns::<_, N, INVERSE>(input, 0);
    if N == 32 {
        let lo = four::<_, INVERSE>(a[0]);
        let hi = four::<_, INVERSE>(a[1]);
        let rows: [_; 4] = from_fn(|i| [lo[i].0, hi[i].0]);
        return *rows
            .as_flattened()
            .as_flattened()
            .first_chunk::<N>()
            .unwrap();
    }
    let b = columns::<_, N, INVERSE>(input, 4);
    let c = columns::<_, N, INVERSE>(input, 8);
    let d = columns::<_, N, INVERSE>(input, 12);
    let [lo_even, lo_odd] = sixteen::<_, N, INVERSE>([a[0], b[0], c[0], d[0]]);
    let [hi_even, hi_odd] = sixteen::<_, N, INVERSE>([a[1], b[1], c[1], d[1]]);
    let pairs: [_; 8] = from_fn(|i| [lo_even[i].0, hi_even[i].0, lo_odd[i].0, hi_odd[i].0]);
    *pairs
        .as_flattened()
        .as_flattened()
        .first_chunk::<N>()
        .unwrap()
}

#[cfg(test)]
#[test]
fn public_dispatch() {
    use crate::planner::{Algorithm, FftPlan};
    fn check<T: FftScalar, const N: usize, const INVERSE: bool>() {
        let plan = FftPlan::<N, INVERSE>::algorithm::<T>();
        assert_eq!(
            matches!(plan, Algorithm::Interleaved),
            T::Simd::LANES > 1,
            "unexpected plan for size {N}, {}, inverse={INVERSE}",
            core::any::type_name::<T>()
        );
    }
    fn check_size<const N: usize>() {
        check::<f32, N, false>();
        check::<f32, N, true>();
        check::<f64, N, false>();
        check::<f64, N, true>();
    }
    check_size::<8>();
    check_size::<16>();
    check_size::<32>();
    check_size::<64>();
    check_size::<128>();

    for n in 1..=crate::MAX_LEN {
        if let Some(height) = mixed::radix(n) {
            assert!(n.is_multiple_of(height) && n / height >= 4);
        }
    }
    check_size::<{ 8 * 17 }>();
    check_size::<{ 8 * 19 }>();
    check_size::<{ 8 * 23 }>();
    assert!(matches!(
        FftPlan::<6, false>::algorithm::<f32>(),
        Algorithm::Radix3PowerOfTwo
    ));
    assert!(!matches!(
        FftPlan::<17, true>::algorithm::<f64>(),
        Algorithm::Interleaved
    ));
}
