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
                        #[cfg(feature = "planner-audit-power-packed")]
                        { packed::<T, B, N, INVERSE, $h, $c, W, {$h/4}> }
                        #[cfg(not(feature = "planner-audit-power-packed"))]
                        if cfg!(feature="planner-audit-power-thin") {
                            super::passes::<T,B,N,INVERSE,8,{$h*$c/8},W,8,true>
                        } else if cfg!(feature="planner-audit-power-rows16") {
                            super::passes::<T,B,N,INVERSE,16,{$h*$c/16},W,16,true>
                        } else if cfg!(feature="planner-audit-power-rows32") {
                            super::passes::<T,B,N,INVERSE,32,{$h*$c/32},W,32,true>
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

const RADIX: usize = if cfg!(feature = "planner-audit-power-eight") {
    8
} else {
    4
};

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
    product: impl Fn(V, Complex<T>) -> V,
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
                #[cfg(feature = "planner-audit-power-pressure")]
                if $r == 8 {
                    split_eight::<V, N, INVERSE, { $s }>(chunk, &product);
                    continue;
                }
                for j in 0..$s {
                    let x = butterfly::<_, N, INVERSE, $r, _>(|i| {
                        let a = chunk[i * $s + j];
                        if i == 0 {
                            a
                        } else {
                            product(
                                a,
                                crate::scalar_twiddle::<N, INVERSE, T>(i * j * (N / ($s * $r))),
                            )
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
    if RADIX == 4 {
        level!(256);
        level!(1024);
    }
    bins
}

// Factor the twiddled radix-8 stage into two radix-4 passes and a merge.
// Materialize the two halves in the same scratch slots, trading additional
// traffic for fewer simultaneous real/imaginary vectors on AVX.
#[cfg(feature = "planner-audit-power-pressure")]
#[inline(always)]
fn split_eight<
    V: MixedValue<Scalar: FftRoots<N>>,
    const N: usize,
    const INVERSE: bool,
    const S: usize,
>(
    chunk: &mut [V],
    product: &impl Fn(V, Complex<V::Scalar>) -> V,
) {
    for parity in 0..2 {
        for j in 0..S {
            let half = butterfly::<_, N, INVERSE, 4, _>(|k| {
                let i = 2 * k + parity;
                let x = chunk[i * S + j];
                if i == 0 {
                    x
                } else {
                    product(
                        x,
                        crate::scalar_twiddle::<N, INVERSE, _>(i * j * (N / (8 * S))),
                    )
                }
            });
            for (k, x) in half.into_iter().enumerate() {
                chunk[(2 * k + parity) * S + j] = x;
            }
        }
    }
    // Consume pairs 0, 2, 1, 3. Save only the even values whose slots
    // would be overwritten before their pair is read. This avoids a
    // separate permutation and bounds the live set during the merge.
    for j in 0..S {
        let even2 = chunk[4 * S + j];
        let even0 = chunk[j];
        let odd0 = chunk[S + j];
        chunk[j] = even0.add(odd0);
        chunk[4 * S + j] = even0.sub(odd0);

        let even1 = chunk[2 * S + j];
        let even3 = chunk[6 * S + j];
        let odd2 = chunk[5 * S + j].turn::<INVERSE>();
        chunk[2 * S + j] = even2.add(odd2);
        chunk[6 * S + j] = even2.sub(odd2);

        let odd1 = chunk[3 * S + j];
        let w1 = odd1.add(odd1.turn::<INVERSE>()).scale();
        chunk[S + j] = even1.add(w1);
        chunk[5 * S + j] = even1.sub(w1);

        let odd3 = chunk[7 * S + j];
        let w3 = odd3.turn::<INVERSE>().sub(odd3).scale();
        chunk[3 * S + j] = even3.add(w3);
        chunk[7 * S + j] = even3.sub(w3);
    }
}

// Keep complex pairs together throughout both passes, including cross
// products and the transpose. Four independent columns occupy one AVX
// register for f32 and two for f64.
#[cfg(feature = "planner-audit-power-packed")]
#[inline(always)]
fn packed<
    T: FftRoots<N>,
    B: Tile<T, W>,
    const N: usize,
    const INVERSE: bool,
    const H: usize,
    const C: usize,
    const W: usize,
    const GROUPS: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    use crate::interleaved::Row;
    const {
        assert!(H == 4 * GROUPS && C.is_multiple_of(4) && H * C == N);
    }
    let roots = &const {
        let mut table = [[T::VALUES[0]; C]; H];
        let mut r = 0;
        while r < H {
            let mut c = 0;
            while c < C {
                table[r][c] = T::VALUES[r * c];
                c += 1;
            }
            r += 1;
        }
        table
    };
    let mul = |x: Row<T>, w| Row(B::packed_product(x.0, [w; 4]));
    let zero = Row([Complex::new(T::zero(), T::zero()); 4]);
    let mut matrix = [[MaybeUninit::<Row<T>>::uninit(); GROUPS]; C];
    let mut first = [MaybeUninit::new(zero); H];
    for c in (0..C).step_by(4) {
        let bins = columns::<T, _, N, INVERSE, H>(
            &mut first,
            |r| Row(*input[r * C + c..].first_chunk().unwrap()),
            mul,
        );
        for (group, rows) in bins.as_chunks::<4>().0.iter().enumerate() {
            let tile = Row::transpose(core::array::from_fn(|i| {
                let k = 4 * group + i;
                if k == 0 {
                    return rows[i].0;
                }
                let mut w = *roots[k][c..].first_chunk::<4>().unwrap();
                if !INVERSE {
                    for root in &mut w {
                        root.im = -root.im;
                    }
                }
                B::packed_product(rows[i].0, w)
            }));
            for (j, row) in tile.into_iter().enumerate() {
                matrix[c + j][group].write(row);
            }
        }
    }
    let mut second = [MaybeUninit::new(zero); C];
    for group in 0..GROUPS {
        let bins = columns::<T, _, N, INVERSE, C>(
            &mut second,
            |r| {
                // SAFETY: C is divisible by four and each tile wrote all four
                // columns for every group before this pass. Row is Copy.
                unsafe { matrix[r][group].assume_init_read() }
            },
            mul,
        );
        for (r, row) in bins.iter().enumerate() {
            output[r * H + group * 4..][..4].copy_from_slice(&row.0);
        }
    }
}
