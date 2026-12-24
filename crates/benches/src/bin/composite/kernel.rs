//! Two-pass transforms using the destination as the intermediate matrix.
use monarch_butterfly::{fft, ifft, FftRoots};
use num_complex::Complex;

// Take the address of a concrete promoted constant. Copying the entire
// generic root table onto the stack would defeat output reuse.
pub trait Roots<const N: usize>: Sized + 'static {
    const TABLE: &'static [Complex<Self>; N];
}
impl<const N: usize> Roots<N> for f32 {
    const TABLE: &'static [Complex<Self>; N] = &<Self as FftRoots<N>>::VALUES;
}
impl<const N: usize> Roots<N> for f64 {
    const TABLE: &'static [Complex<Self>; N] = &<Self as FftRoots<N>>::VALUES;
}

const fn inverse_mod(a: usize, b: usize) -> usize {
    let mut i = 1;
    while i < b && i * a % b != 1 {
        i += 1;
    }
    assert!(i < b, "Good-Thomas requires coprime dimensions");
    i
}

// Share each fixed-size butterfly across shapes.
#[inline(never)]
fn leaf<T: FftRoots<M>, const M: usize, const INV: bool>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    if INV {
        ifft::<M, T>(input, output)
    } else {
        fft::<M, T>(input, output)
    }
}

#[inline(never)]
fn first<
    T: FftRoots<A> + FftRoots<B> + Roots<N>,
    const N: usize,
    const A: usize,
    const B: usize,
    const INV: bool,
    const GOOD_THOMAS: bool,
>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    const {
        assert!(N > 200 && N <= 16_384);
        assert!(A > 1 && B > 1 && A <= 200 && B <= 200 && A * B == N);
    }
    let inv = const {
        if GOOD_THOMAS {
            inverse_mod(A, B)
        } else {
            0
        }
    };
    assert_eq!(input.len(), N);
    assert_eq!(output.len(), N);
    let zero = Complex::new(T::zero(), T::zero());
    let mut row = [zero; A];
    for (j, dest) in output.as_chunks_mut::<A>().0.iter_mut().enumerate() {
        if GOOD_THOMAS {
            // n = j * A * inv + i * B (mod N). This absorbs the
            // inter-stage twiddles into the two index permutations.
            let mut k = j * inv % B * A;
            for v in &mut row {
                *v = input[k];
                k += B;
                if k >= N {
                    k -= N;
                }
            }
        } else {
            for i in 0..A {
                row[i] = input[j + i * B];
            }
        }
        leaf::<T, A, INV>(&row, dest);
    }
}

#[inline(never)]
pub fn transform<
    T: FftRoots<A> + FftRoots<B> + Roots<N>,
    const N: usize,
    const A: usize,
    const B: usize,
    const INV: bool,
    const GOOD_THOMAS: bool,
>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    first::<T, N, A, B, INV, GOOD_THOMAS>(input, output);
    let inv = const {
        if GOOD_THOMAS {
            inverse_mod(A, B)
        } else {
            0
        }
    };
    let zero = Complex::new(T::zero(), T::zero());
    let mut column = [zero; B];
    let mut bins = [zero; B];
    for u in 0..A {
        // All final k = u + v*A belong to this same column. Read it
        // completely before overwriting any entries, including for A != B.
        for j in 0..B {
            let x = output[u + j * A];
            column[j] = twiddle::<T, N, INV, GOOD_THOMAS>(x, u, j);
        }
        leaf::<T, B, INV>(&column, &mut bins);
        let shift = u * inv % B;
        for v in 0..B {
            output[u + v * A] = bins[(v + shift) % B];
        }
    }
}

#[inline(always)]
fn twiddle<
    T: monarch_butterfly::FftScalar + Roots<N>,
    const N: usize,
    const INV: bool,
    const GT: bool,
>(
    x: Complex<T>,
    u: usize,
    j: usize,
) -> Complex<T> {
    if GT || u == 0 {
        x
    } else {
        let w = T::TABLE[u * j];
        x * Complex::new(w.re, if INV { w.im } else { -w.im })
    }
}

/// Gather four adjacent columns together, retaining the same leaf calls.
#[inline(never)]
pub fn blocked<
    T: FftRoots<A> + FftRoots<B> + Roots<N>,
    const N: usize,
    const A: usize,
    const B: usize,
    const INV: bool,
    const GOOD_THOMAS: bool,
>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    first::<T, N, A, B, INV, GOOD_THOMAS>(input, output);
    let inv = const {
        if GOOD_THOMAS {
            inverse_mod(A, B)
        } else {
            0
        }
    };
    let zero = Complex::new(T::zero(), T::zero());

    let mut columns = [[zero; B]; 4];
    let mut bins = [[zero; B]; 4];
    for base in (0..A).step_by(4) {
        let width = (A - base).min(4);
        for j in 0..B {
            for (lane, column) in columns[..width].iter_mut().enumerate() {
                let u = base + lane;
                column[j] = twiddle::<T, N, INV, GOOD_THOMAS>(output[j * A + u], u, j);
            }
        }
        for lane in 0..width {
            leaf::<T, B, INV>(&columns[lane], &mut bins[lane]);
        }
        for v in 0..B {
            for (lane, column) in bins[..width].iter().enumerate() {
                let u = base + lane;
                output[v * A + u] = column[(v + u * inv) % B];
            }
        }
    }
}

/// Compute W first-pass rows or second-pass columns per butterfly.
/// Tail lanes are independent and never stored into the next group.
#[inline(never)]
pub fn batched<
    T: FftRoots<A> + FftRoots<B> + Roots<N> + monarch_butterfly::Batch<W>,
    const W: usize,
    const N: usize,
    const A: usize,
    const B: usize,
    const INV: bool,
    const GOOD_THOMAS: bool,
>(
    input: &[Complex<T>],
    output: &mut [Complex<T>],
) {
    const {
        assert!(A * B == N && N > 200 && N <= 16384 && A <= 200 && B <= 200);
    }
    assert_eq!(input.len(), N);
    assert_eq!(output.len(), N);
    let inv = const {
        if GOOD_THOMAS {
            inverse_mod(A, B)
        } else {
            0
        }
    };
    let zero = Complex::new(T::zero(), T::zero());
    let mut rows = [[zero; W]; A];
    let mut bins = rows;
    for base in (0..B).step_by(W) {
        let width = (B - base).min(W);
        for (i, row) in rows.iter_mut().enumerate() {
            if GOOD_THOMAS {
                for (lane, value) in row[..width].iter_mut().enumerate() {
                    let j = base + lane;
                    *value = input[(j * inv % B * A + i * B) % N];
                }
            } else {
                row[..width].copy_from_slice(&input[i * B + base..][..width]);
            }
        }
        T::batch::<A, INV>(&rows, &mut bins);
        for lane in 0..width {
            for (u, row) in bins.iter().enumerate() {
                output[(base + lane) * A + u] = row[lane];
            }
        }
    }
    let mut columns = [[zero; W]; B];
    let mut bins = columns;
    for base in (0..A).step_by(W) {
        let width = (A - base).min(W);
        for (j, row) in columns.iter_mut().enumerate() {
            for (lane, value) in row[..width].iter_mut().enumerate() {
                let u = base + lane;
                *value = twiddle::<T, N, INV, GOOD_THOMAS>(output[j * A + u], u, j);
            }
        }
        T::batch::<B, INV>(&columns, &mut bins);
        for v in 0..B {
            if GOOD_THOMAS {
                for (lane, dest) in output[v * A + base..][..width].iter_mut().enumerate() {
                    let u = base + lane;
                    *dest = bins[(v + u * inv) % B][lane];
                }
            } else {
                output[v * A + base..][..width].copy_from_slice(&bins[v][..width]);
            }
        }
    }
}
