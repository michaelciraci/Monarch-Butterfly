//! Grouped Rader inverse with spectral multiplication on load.
use super::*;

type Kernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N], &[Complex<f64>]);

pub(crate) const fn select<T: FftRoots<N>, const N: usize>() -> Option<Kernel<T, N>> {
    // N is the inner length. Both SSE2 f64 directions at primes 131 and
    // 151 crossed below RustFFT on both measured Xeons.
    if !cfg!(target_arch = "x86_64")
        || cfg!(feature = "planner-audit-legacy-product")
        || T::Simd::LANES != 2
        || !matches!(N, 130 | 150)
    {
        return None;
    }
    Some(grouped::<T, N>())
}

const fn grouped<T: FftRoots<N>, const N: usize>() -> Kernel<T, N> {
    macro_rules! heights {
        ($at:ident, $($h:literal => $bins:expr),+ $(,)?) => {
            match scheduled_radix(N,T::Simd::LANES) {
                $(Some($h) => width::<T,N,$h>(),)+
                _ => unreachable!(),
            }
        };
    }
    butterflies!(heights, at)
}

const fn width<T: FftRoots<N>, const N: usize, const H: usize>() -> Kernel<T, N> {
    macro_rules! widths {
        ($at:ident, $($w:literal => $bins:expr),+ $(,)?) => {
            match N/H {
                $($w => run::<T,N,H,$w,{($w as usize).div_ceil(4)}>,)+
                _ => unreachable!(),
            }
        };
    }
    butterflies!(widths, at)
}

#[inline(always)]
fn run<T: FftRoots<N>, const N: usize, const H: usize, const W: usize, const GROUPS: usize>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
    kernel: &[Complex<f64>],
) {
    const B: usize = 4;
    const {
        assert!(H * W == N && GROUPS == W.div_ceil(B));
    }
    let first: [[[Complex<T>; B]; H]; GROUPS] = unrolled(|g| {
        let start = g * B;
        let bins = butterfly::<_, N, true, H, _>(|r| {
            let index = |lane: usize| r * W + (start + lane).min(W - 1);
            let row = Row(from_fn(|lane| input[index(lane)]));
            if !cfg!(feature = "planner-audit-grouped") {
                row.mul_roots(from_fn(|lane| {
                    let z = kernel[index(lane)];
                    Complex::new(T::from_f64(z.re), T::from_f64(z.im))
                }))
            } else {
                row
            }
        });
        unrolled(|k| {
            let row = bins[k].twiddle::<N, true>(k, start);
            from_fn(|i| row.0[i])
        })
    });
    // Only live lanes reach the output. Constant indices let LLVM fold
    // the transpose into shuffles without an explicit scratch copy.
    let _ = unrolled::<_, H>(|base| {
        if base % B == 0 {
            let bins = butterfly::<_, N, true, W, _>(|c| {
                Row(from_fn(|i| first[c / B][(base + i).min(H - 1)][c % B]))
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
    let enabled = cfg!(target_arch = "x86_64")
        && !cfg!(feature = "planner-audit-legacy-product")
        && <f64 as FftScalar>::Simd::LANES == 2;
    assert_eq!(const { select::<f64, 130>().is_some() }, enabled);
    assert_eq!(const { select::<f64, 150>().is_some() }, enabled);
    assert!(const { select::<f32, 130>().is_none() });
    assert!(const { select::<f64, 112>().is_none() });
}

// Exercise the grouped arithmetic even when the host uses a different plan.
#[test]
fn grouped_product_matches_separate_inverse() {
    fn check<const N: usize>()
    where
        f64: FftRoots<N>,
    {
        let input = from_fn(|i| Complex::new((i % 7) as f64, (i % 11) as f64));
        let kernel: [_; N] = from_fn(|i| Complex::new((i % 13) as f64, -(i as f64)));
        let spectrum: [_; N] = from_fn(|i| input[i] * kernel[i]);
        let mut expected = [Complex::new(0.0, 0.0); N];
        crate::ifft::<N, f64>(&spectrum, &mut expected);
        let mut actual = [Complex::new(0.0, 0.0); N];
        let run = const { grouped::<f64, N>() };
        let source = if cfg!(feature = "planner-audit-grouped") {
            &spectrum
        } else {
            &input
        };
        run(source, &mut actual, &kernel);
        for (i, (a, b)) in actual.into_iter().zip(expected).enumerate() {
            assert!((a - b).norm_sqr() < 1e-16, "N={N}, bin {i}: {a:?} vs {b:?}");
        }
    }
    check::<130>();
    check::<150>();
}
