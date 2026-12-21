//! Pack three or four independent large prime transforms into SIMD rows.
use super::{butterfly, from_fn, Complex, FftRoots, Row, SimdBackend};

type Kernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N]);

pub(crate) const fn supports_four(n: usize) -> bool {
    n.is_multiple_of(4) && n / 4 > 31 && crate::factors::is_prime(n / 4)
}

// Two scalar lanes identify SSE2 f64 on x86-64. Four lanes can mean
// either SSE2 f32 or AVX f64, both of which use only full rows.
const fn height(n: usize, lanes: usize) -> Option<usize> {
    if supports_four(n) {
        Some(4)
    } else if lanes == 2 && n.is_multiple_of(3) && n / 3 > 31 && crate::factors::is_prime(n / 3) {
        Some(3)
    } else {
        None
    }
}

pub(crate) const fn kernel<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
) -> Option<Kernel<T, N>> {
    // Stable Rust needs literal widths. Only the selected kernel is instantiated.
    macro_rules! widths {
        ($h:literal, $($w:literal),*) => {
            match N / $h {
                $($w => Some(transform::<T, N, INVERSE, $h, $w, { $w / 2 }>),)*
                _ => None,
            }
        };
    }
    match height(N, T::Simd::LANES) {
        Some(4) => widths!(4, 37, 41, 43, 47, 53, 59, 61),
        Some(3) => widths!(3, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83),
        _ => None,
    }
}

fn transform<
    T: FftRoots<N>,
    const N: usize,
    const INV: bool,
    const H: usize,
    const W: usize,
    const HALF: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    const {
        assert!(N == H * W && W == 2 * HALF + 1);
    }
    // Three rows pad the last lane. Only the live lanes reach the output.
    let rows: [Row<T>; W] = from_fn(|c| {
        let bins = butterfly::<_, N, INV, H, _>(|i| Row([input[i * W + c]; 4]));
        Row(from_fn(|lane| bins[lane.min(H - 1)].0[0])).twiddle::<N, INV>(c, 0)
    });
    let mut store = |k: usize, row: Row<T>| {
        output[k * H..(k + 1) * H].copy_from_slice(&row.0[..H]);
    };
    // Symmetric input pairs contribute to both k and W-k. Keep the
    // frequency loop rolled and read contiguous coefficients per bin.
    let roots = &const {
        let mut table = [[T::VALUES[0]; HALF]; HALF];
        let mut i = 0;
        while i < HALF {
            let mut j = 0;
            while j < HALF {
                table[i][j] = T::VALUES[((i + 1) * (j + 1) % W) * (N / W)];
                j += 1;
            }
            i += 1;
        }
        table
    };
    let sums: [_; HALF] = from_fn(|i| rows[i + 1].add(rows[W - 1 - i]));
    let diffs: [_; HALF] = from_fn(|i| rows[i + 1].sub(rows[W - 1 - i]));
    store(0, sums.iter().copied().fold(rows[0], Row::add));
    for (i, weights) in roots.iter().enumerate() {
        let [lo, hi] = super::odd_pair::<_, INV, HALF>(rows[0], &sums, &diffs, weights);
        store(i + 1, lo);
        store(W - 1 - i, hi);
    }
}

#[test]
fn packed_shapes_match_supported_widths() {
    for n in 1..=crate::MAX_LEN {
        for lanes in [2, 4, 8] {
            let expected = [4, 3].into_iter().find(|&h| {
                (h == 4 || lanes == 2)
                    && n.is_multiple_of(h)
                    && matches!(
                        n / h,
                        37 | 41 | 43 | 47 | 53 | 59 | 61 | 67 | 71 | 73 | 79 | 83
                    )
            });
            assert_eq!(height(n, lanes), expected, "n={n}, lanes={lanes}");
        }
    }
}

#[test]
fn selected_kernels_preserve_bin_order() {
    fn check<const N: usize, const INVERSE: bool>() {
        let run = const { kernel::<f64, N, INVERSE>() }.unwrap();
        let mut input = [Complex::new(0.0, 0.0); N];
        input[1] = Complex::new(1.0, 0.0);
        let mut output = [Complex::new(0.0, 0.0); N];
        run(&input, &mut output);
        for (k, value) in output.iter().enumerate() {
            let root = crate::scalar_twiddle::<N, INVERSE, f64>(k);
            assert!((*value - root).norm_sqr() < 1e-20);
        }
    }
    check::<148, false>();
    check::<188, true>();
    if <<f64 as crate::FftScalar>::Simd as SimdBackend<f64>>::LANES == 2 {
        check::<111, false>();
        check::<183, true>();
    }
}
