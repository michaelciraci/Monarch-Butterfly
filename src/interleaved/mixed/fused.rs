//! Feed the second butterfly directly from fixed-size first-pass results.
//! The standalone experiment keeps one complex SIMD register per group.
//! The Rader experiment multiplies each input group as it is loaded.
use super::*;

type Kernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N], &[Complex<f64>]);

pub(crate) const fn standalone(n: usize) -> bool {
    if !cfg!(feature = "planner-audit-fused") || !supports(n) || n.is_power_of_two() {
        return false;
    }
    let factors = crate::factorize(n);
    factors.factors[factors.len - 1] == 3
}

pub(crate) const fn product(n: usize) -> bool {
    cfg!(feature = "planner-audit-product") && n >= 100 && !n.is_power_of_two() && supports(n)
}

// Select the same pair as the mixed planner before specializing the two
// dimensions and the number of live complex lanes per group.
pub(crate) const fn select<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const PRODUCT: bool,
>() -> Option<Kernel<T, N>> {
    let enabled = if PRODUCT { product(N) } else { standalone(N) };
    if !enabled {
        return None;
    }
    macro_rules! heights {
        ($at:ident, $($h:literal => $bins:expr),+ $(,)?) => {
            match scheduled_radix(N,T::Simd::LANES) {
                $(Some($h) => Some(width::<T,N,INVERSE,PRODUCT,$h>()),)+
                _ => unreachable!(),
            }
        };
    }
    butterflies!(heights, at)
}

const fn width<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const PRODUCT: bool,
    const H: usize,
>() -> Kernel<T, N> {
    macro_rules! widths {
        ($at:ident, $($w:literal => $bins:expr),+ $(,)?) => {
            match N/H {
                $($w => if PRODUCT {
                    run::<T,N,INVERSE,PRODUCT,H,$w,4,{($w as usize).div_ceil(4)}>
                } else if T::Simd::LANES==2 {
                    run::<T,N,INVERSE,PRODUCT,H,$w,1,$w>
                } else {
                    run::<T,N,INVERSE,PRODUCT,H,$w,2,{($w as usize).div_ceil(2)}>
                },)+
                _ => unreachable!(),
            }
        };
    }
    butterflies!(widths, at)
}

#[inline(always)]
fn run<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const PRODUCT: bool,
    const H: usize,
    const W: usize,
    const B: usize,
    const GROUPS: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
    kernel: &[Complex<f64>],
) {
    const {
        assert!(H * W == N && GROUPS == W.div_ceil(B));
    }
    let first: [[[Complex<T>; B]; H]; GROUPS] = unrolled(|g| {
        let start = g * B;
        let bins = butterfly::<_, N, INVERSE, H, _>(|r| {
            let index = |lane: usize| r * W + (start + lane % B).min(W - 1);
            let row = Row(from_fn(|lane| input[index(lane)]));
            if PRODUCT {
                row.mul_roots(from_fn(|lane| {
                    let z = kernel[index(lane)];
                    Complex::new(T::from_f64(z.re), T::from_f64(z.im))
                }))
            } else {
                row
            }
        });
        unrolled(|k| {
            let row = bins[k].twiddle::<N, INVERSE>(k, start);
            from_fn(|i| row.0[i])
        })
    });
    // Only live lanes reach the output. Constant indices let LLVM fold
    // the transpose into shuffles without an explicit scratch copy.
    let _ = unrolled::<_, H>(|base| {
        if base % B == 0 {
            let bins = butterfly::<_, N, INVERSE, W, _>(|c| {
                Row(from_fn(|i| first[c / B][(base + i % B).min(H - 1)][c % B]))
            });
            let _ = unrolled::<_, W>(|j| {
                for i in 0..B.min(H - base) {
                    output[j * H + base + i] = bins[j].0[i];
                }
            });
        }
    });
}

#[test]
fn fusion_scope() {
    for n in 1..=crate::MAX_LEN {
        assert_eq!(
            standalone(n),
            cfg!(feature = "planner-audit-fused")
                && matches!(
                    n,
                    12 | 18 | 24 | 27 | 36 | 48 | 54 | 72 | 81 | 96 | 108 | 144 | 162 | 192
                )
        );
        for selected in [
            crate::prefer_interleaved_rader::<f32>(n, 4),
            crate::prefer_interleaved_rader::<f64>(n, 2),
        ] {
            assert_eq!(
                selected && product(n - 1),
                cfg!(feature = "planner-audit-product")
                    && matches!(
                        n,
                        101 | 103
                            | 109
                            | 113
                            | 127
                            | 131
                            | 137
                            | 139
                            | 151
                            | 157
                            | 163
                            | 181
                            | 191
                            | 193
                            | 197
                            | 199
                    )
            );
        }
    }
}
