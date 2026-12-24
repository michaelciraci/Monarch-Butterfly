//! Power-of-two audit. Each SIMD lane computes an independent column.
//! The enclosing passes fuse the cross twiddles with the register transpose.
use super::super::MixedValue;
use super::{butterfly, Complex, CrossRoots, FftRoots, Tile};
use core::mem::MaybeUninit;

#[inline(always)]
pub(crate) fn transform<
    T: CrossRoots<N>,
    B: Tile<T, W>,
    const N: usize,
    const INVERSE: bool,
    const W: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    // Stable Rust requires literal const arguments. Split the bits evenly,
    // or hold the first pass at one radix-8 for the long-column control.
    macro_rules! shapes {
        ($($h:literal * $c:literal),*) => {
            const {
                let kernel: fn(&[Complex<T>;N],&mut [Complex<T>;N]) = match N {
                    $(n if n == $h * $c => {
                        if cfg!(feature="planner-audit-power-thin") {
                            super::passes::<T,B,N,INVERSE,8,{$h*$c/8},W,8,true>
                        } else {
                            super::passes::<T,B,N,INVERSE,$h,$c,W,$h,true>
                        }
                    },)*
                    _ => unreachable!(),
                };
                kernel
            }
        }
    }
    let run = shapes!(
        16 * 16,
        32 * 16,
        32 * 32,
        64 * 32,
        64 * 64,
        128 * 64,
        128 * 128
    );
    run(input, output)
}

const RADIX: usize = 8;

// Reverse the remaining mixed-radix digits, excluding the first butterfly.
// For each group, lane i reads offset + i * (D/RADIX) directly from the
// source. No separate digit-reversed matrix is materialized.
const fn offset(mut group: usize, mut span: usize) -> usize {
    let mut index = 0;
    while span > 1 {
        let radix = if span < RADIX { span } else { RADIX };
        span /= radix;
        index += group % radix * span;
        group /= radix;
    }
    index
}

#[inline(always)]
pub(super) fn columns<
    T: FftRoots<N>,
    V: MixedValue<Scalar = T>,
    const N: usize,
    const INVERSE: bool,
    const D: usize,
>(
    storage: &mut [MaybeUninit<V>; D],
    read: impl Fn(usize) -> V,
) -> &[V] {
    const {
        assert!(D.is_power_of_two() && D <= 2048 && D >= RADIX && N.is_multiple_of(D));
    }
    let offsets = &const {
        let mut values = [0usize; D];
        let mut g = 0;
        while g < D / RADIX {
            values[g] = offset(g, D / RADIX);
            g += 1;
        }
        values
    };
    // Write complete groups directly. Never borrow an uninitialized V.
    for (g, chunk) in storage.as_chunks_mut::<RADIX>().0.iter_mut().enumerate() {
        let start = offsets[g];
        let x = butterfly::<_, N, INVERSE, RADIX, _>(|i| read(start + i * (D / RADIX)));
        chunk.write_copy_of_slice(&x);
    }
    // SAFETY: RADIX and D are powers of two with RADIX <= D, so the
    // complete chunks above covered every slot, even with zero fill off.
    let bins = unsafe { storage.assume_init_mut() };
    // Each stage combines R subtransforms of length S. Broadcast a single
    // root across independent columns and keep one butterfly live at a time.
    macro_rules! stage {
        ($s:expr,$r:expr) => {{
            const {
                assert!($r == 2 || $r == 4 || $r == 8);
            }
            for chunk in bins.chunks_exact_mut($s * $r) {
                for j in 0..$s {
                    let x = butterfly::<_, N, INVERSE, $r, _>(|i| {
                        let a = chunk[i * $s + j];
                        if i == 0 {
                            a
                        } else {
                            a.mul_root(crate::scalar_twiddle::<N, INVERSE, T>(
                                i * j * (N / ($s * $r)),
                            ))
                        }
                    });
                    for i in 0..$r {
                        chunk[i * $s + j] = x[i];
                    }
                }
            }
        }};
    }
    macro_rules! level {
        ($s:expr) => {
            if D >= $s * RADIX {
                stage!($s, RADIX);
            } else if D == $s * 4 {
                stage!($s, 4);
            } else if D == $s * 2 {
                stage!($s, 2);
            }
        };
    }
    level!(RADIX);
    level!(RADIX.pow(2));
    level!(RADIX.pow(3));
    bins
}

/// A power-of-two control with explicit dimensions, for the composite benchmark.
#[cfg(feature = "planner-audit-composite")]
pub trait PowerControl: Sized {
    fn power<const N: usize, const H: usize, const C: usize, const INV: bool>(
        x: &[Complex<Self>],
        y: &mut [Complex<Self>],
    );
}

#[cfg(feature = "planner-audit-composite")]
macro_rules! control {
    ($t:ty) => {
        impl PowerControl for $t {
            fn power<const N: usize, const H: usize, const C: usize, const INV: bool>(
                x: &[Complex<Self>],
                y: &mut [Complex<Self>],
            ) {
                type S = <$t as crate::FftScalar>::Simd;
                const W: usize = <S as crate::SimdBackend<$t>>::LANES;
                super::passes::<Self, S, N, INV, H, C, W, H, true>(
                    x.try_into().unwrap(),
                    y.try_into().unwrap(),
                );
            }
        }
    };
}
#[cfg(feature = "planner-audit-composite")]
control!(f32);
#[cfg(feature = "planner-audit-composite")]
control!(f64);
