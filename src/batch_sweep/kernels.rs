//! Test-only FFTs. B is transforms per group, L complex samples per
//! register, W consecutive samples from each transform in a hybrid group.
use crate::butterflies::{inlined_butterfly, unrolled};
use crate::roots::scalar_twiddle;
use crate::simd::interleaved::{load, store};
use crate::simd::{ComplexVector, Interleaved, Split, load_samples, store_samples};
use crate::{Complex, FftScalar, Vector};
use core::array::from_fn;

pub(super) fn current<T: FftScalar, const N: usize, const INV: bool>(
    x: &[Complex<T>],
    y: &mut [Complex<T>],
) {
    if INV {
        crate::ifft::<N, T>(x, y)
    } else {
        crate::fft::<N, T>(x, y)
    }
}

// Transpose W x W independently inside each transform's part of a register.
// Each step swaps one bit of the row index with one bit of the column.
#[inline(always)]
fn transpose<T: FftScalar, const W: usize>(mut rows: [Interleaved<T>; W]) -> [Interleaved<T>; W] {
    // Keep the lane maps independent of the row index. A captured row
    // can turn a 16-lane pick into an out-of-line array construction.
    #[inline(always)]
    fn stage<T: FftScalar, const W: usize, const MASK: usize>(
        rows: [Interleaved<T>; W],
    ) -> [Interleaved<T>; W] {
        // Each complex sample occupies two scalar lanes. The selected
        // column bit chooses the source row, and the row bit replaces it.
        #[inline(always)]
        fn lane<const MASK: usize, const ROW: usize, T: FftScalar>(i: usize) -> usize {
            if i & MASK == ROW {
                i
            } else {
                T::Simd::LANES + (i ^ MASK)
            }
        }
        let bit = MASK / 2;
        unrolled(
            #[inline(always)]
            |r| {
                let a = rows[r].0;
                let b = rows[r ^ bit].0;
                Interleaved::new(if r & bit == 0 {
                    a.pick(b, lane::<MASK, 0, T>)
                } else {
                    a.pick(b, lane::<MASK, MASK, T>)
                })
            },
        )
    }
    const { assert!(matches!(W, 2 | 4)) }
    rows = stage::<T, W, 2>(rows);
    if W == 4 {
        rows = stage::<T, W, 4>(rows);
    }
    rows
}

// One two-pass matrix per transform. Pack on load and scatter on store,
// so the contiguous benchmark includes the cost of the layout.
#[inline(always)]
fn tile<
    T: FftScalar,
    const N: usize,
    const INV: bool,
    const H: usize,
    const C: usize,
    const L: usize,
    const B: usize,
    const W: usize,
    const GROUPS: usize,
    const TILES: usize,
>(
    x: &[Complex<T>],
    y: &mut [Complex<T>],
) {
    const {
        assert!(H * C == N && L == B * W && matches!(W, 2 | 4));
        assert!(GROUPS == C.div_ceil(W) && TILES == H.div_ceil(W));
    }
    let zero = Complex::new(T::zero(), T::zero());
    let tiles: [[[Interleaved<T>; W]; TILES]; GROUPS] = unrolled(
        #[inline(always)]
        |g| {
            let bins = inlined_butterfly::<_, N, INV, H, _>(
                #[inline(always)]
                |r| {
                    // LLVM leaves `from_fn` out of line at 100 points.
                    let values: [_; L] = unrolled(
                        #[inline(always)]
                        |i| {
                            let col = g * W + i % W;
                            if col < C {
                                x[i / W * N + r * C + col]
                            } else {
                                zero
                            }
                        },
                    );
                    Interleaved::<T>::new(load::<T, T::Simd, L>(&values))
                },
            );
            unrolled(
                #[inline(always)]
                |t| {
                    transpose::<T, W>(unrolled(
                        #[inline(always)]
                        |j| {
                            let r = t * W + j;
                            if r >= H {
                                return bins[0];
                            }
                            if r == 0 {
                                return bins[r];
                            }
                            let roots: [_; L] =
                                from_fn(|i| scalar_twiddle::<N, INV, T>(r * (g * W + i % W)));
                            let v = load::<T, T::Simd, L>(&roots);
                            bins[r].product(v.pick(v, |i| i & !1), v.pick(v, |i| i | 1))
                        },
                    ))
                },
            )
        },
    );
    unrolled::<(), TILES>(
        #[inline(always)]
        |t| {
            let bins = inlined_butterfly::<_, N, INV, C, _>(
                #[inline(always)]
                |c| tiles[c / W][t][c % W],
            );
            unrolled::<(), C>(
                #[inline(always)]
                |k| {
                    let mut out = [zero; L];
                    store::<T, T::Simd, L>(bins[k], &mut out);
                    for (i, value) in out.into_iter().enumerate() {
                        let row = t * W + i % W;
                        if row < H {
                            y[i / W * N + k * H + row] = value;
                        }
                    }
                },
            );
        },
    );
}

pub(super) fn hybrid<
    T: FftScalar,
    const N: usize,
    const INV: bool,
    const H: usize,
    const C: usize,
    const L: usize,
    const B: usize,
    const W: usize,
    const G: usize,
    const R: usize,
>(
    x: &[Complex<T>],
    y: &mut [Complex<T>],
) {
    let end = x.len() / (B * N) * (B * N);
    for (src, dst) in x[..end]
        .chunks_exact(B * N)
        .zip(y[..end].chunks_exact_mut(B * N))
    {
        tile::<T, N, INV, H, C, L, B, W, G, R>(src, dst);
    }
    if end < x.len() {
        current::<T, N, INV>(&x[end..], &mut y[end..]);
    }
}

// All lanes follow the same butterfly. For small lengths run one complete
// butterfly. Larger lengths use the same H x C factorization as the hybrid.
#[inline(always)]
fn across<V: ComplexVector, const N: usize, const INV: bool, const H: usize, const C: usize>(
    read: impl Fn(usize) -> V,
    mut write: impl FnMut(usize, V),
) {
    const {
        assert!(N == H * C);
    }
    if N == 8 {
        let bins = inlined_butterfly::<V, N, INV, 8, _>(read);
        for (i, v) in bins.into_iter().enumerate() {
            write(i, v);
        }
        return;
    }
    if N == 16 {
        let bins = inlined_butterfly::<V, N, INV, 16, _>(read);
        for (i, v) in bins.into_iter().enumerate() {
            write(i, v);
        }
        return;
    }
    let tmp: [[_; H]; C] = from_fn(|c| {
        let bins = inlined_butterfly::<V, N, INV, H, _>(|r| read(r * C + c));
        from_fn(|r| {
            if r == 0 || c == 0 {
                bins[r]
            } else {
                bins[r].mul_root(scalar_twiddle::<N, INV, V::Scalar>(r * c))
            }
        })
    });
    for (r, _) in tmp[0].iter().enumerate() {
        let bins = inlined_butterfly::<V, N, INV, C, _>(|c| tmp[c][r]);
        for (k, v) in bins.into_iter().enumerate() {
            write(k * H + r, v);
        }
    }
}

// Transpose L x L tiles between contiguous FFTs and sample-major groups.
// Both directions use the same transpose. Handle a final short tile separately.
#[inline(always)]
fn reorder<T: FftScalar, const N: usize, const B: usize, const L: usize, const PACK: bool>(
    x: &[Complex<T>],
    y: &mut [Complex<T>],
) {
    const {
        assert!(B.is_multiple_of(L));
    }
    for b in (0..B).step_by(L) {
        let end = N / L * L;
        for k in (0..end).step_by(L) {
            let rows: [_; L] = from_fn(|i| {
                let start = if PACK {
                    (b + i) * N + k
                } else {
                    (k + i) * B + b
                };
                load::<T, T::Simd, L>(&x[start..])
            });
            for (i, row) in T::Simd::transpose_samples(rows).into_iter().enumerate() {
                let start = if PACK {
                    (k + i) * B + b
                } else {
                    (b + i) * N + k
                };
                store::<T, T::Simd, L>(Interleaved::new(row), &mut y[start..]);
            }
        }
        for k in end..N {
            for j in b..b + L {
                let (a, c) = (j * N + k, k * B + j);
                if PACK {
                    y[c] = x[a];
                } else {
                    y[a] = x[c];
                }
            }
        }
    }
}

// Compare gathering/scattering in the butterflies with explicit transposes.
// Keep the exact same packed kernel for the two layout measurements.
#[inline(never)]
fn group<
    T: FftScalar,
    const N: usize,
    const INV: bool,
    const H: usize,
    const C: usize,
    const L: usize,
    const B: usize,
    const DIRECT: bool,
>(
    x: &[Complex<T>],
    y: &mut [Complex<T>],
) {
    const {
        assert!(B == L || B == 2 * L);
    }
    let read = |i: usize| -> [Complex<T>; B] {
        if DIRECT {
            from_fn(|lane| x[lane * N + i])
        } else {
            *x[i * B..].first_chunk().unwrap()
        }
    };
    let write = |i: usize, values: [Complex<T>; B]| {
        if DIRECT {
            for (lane, v) in values.into_iter().enumerate() {
                y[lane * N + i] = v;
            }
        } else {
            y[i * B..][..B].copy_from_slice(&values);
        }
    };
    run_group::<T, N, INV, H, C, L, B, _, _>(read, write);
}

#[inline(always)]
fn run_group<
    T: FftScalar,
    const N: usize,
    const INV: bool,
    const H: usize,
    const C: usize,
    const L: usize,
    const B: usize,
    R: Fn(usize) -> [Complex<T>; B],
    S: FnMut(usize, [Complex<T>; B]),
>(
    read: R,
    write: S,
) {
    let run: fn(R, S) = const {
        if B == L {
            |read, mut write| {
                across::<Interleaved<T>, N, INV, H, C>(
                    |i| Interleaved::new(load::<T, T::Simd, L>(&read(i))),
                    |i, v| {
                        let mut out = [Complex::new(T::zero(), T::zero()); B];
                        store::<T, T::Simd, L>(v, &mut out);
                        write(i, out);
                    },
                );
            }
        } else {
            |read, mut write| {
                across::<Split<T, T::Simd>, N, INV, H, C>(
                    |i| {
                        let [re, im] =
                            T::Simd::split_lanes(load_samples::<T, T::Simd, B>(&read(i)));
                        Split::new(re, im)
                    },
                    |i, v| {
                        let mut out = [Complex::new(T::zero(), T::zero()); B];
                        store_samples::<T, T::Simd, B>(T::Simd::join_lanes([v.re, v.im]), &mut out);
                        write(i, out);
                    },
                );
            }
        }
    };
    run(read, write)
}

pub(super) fn full<
    T: FftScalar,
    const N: usize,
    const INV: bool,
    const H: usize,
    const C: usize,
    const L: usize,
    const B: usize,
    const PREPACKED: bool,
    const DIRECT: bool,
>(
    x: &[Complex<T>],
    y: &mut [Complex<T>],
) {
    let end = x.len() / (B * N) * (B * N);
    let zero = Complex::new(T::zero(), T::zero());
    let mut a = [[zero; B]; N];
    let mut b = [[zero; B]; N];
    for (src, dst) in x[..end]
        .chunks_exact(B * N)
        .zip(y[..end].chunks_exact_mut(B * N))
    {
        if PREPACKED || DIRECT {
            group::<T, N, INV, H, C, L, B, DIRECT>(src, dst);
        } else {
            reorder::<T, N, B, L, true>(src, a.as_flattened_mut());
            group::<T, N, INV, H, C, L, B, false>(a.as_flattened(), b.as_flattened_mut());
            reorder::<T, N, B, L, false>(b.as_flattened(), dst);
        }
    }
    if end < x.len() {
        current::<T, N, INV>(&x[end..], &mut y[end..]);
    }
}
