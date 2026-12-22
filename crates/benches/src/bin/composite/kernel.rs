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

    let mut column = [zero; B];
    let mut bins = [zero; B];
    for u in 0..A {
        // All final k = u + v*A belong to this same column. Read it
        // completely before overwriting any entries, including for A != B.
        for j in 0..B {
            let x = output[u + j * A];
            column[j] = if GOOD_THOMAS || u == 0 {
                x
            } else {
                let w = T::TABLE[u * j];
                x * Complex::new(w.re, if INV { w.im } else { -w.im })
            };
        }
        leaf::<T, B, INV>(&column, &mut bins);
        let shift = u * inv % B;
        for v in 0..B {
            output[u + v * A] = bins[(v + shift) % B];
        }
    }
}
