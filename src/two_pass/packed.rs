//! Pack three or four independent large prime transforms into SIMD rows.
use super::Row;
use crate::butterflies::{butterfly, odd_pair};
use crate::roots::{directed, spread};
use crate::with_const::with_const;
use crate::{Complex, FftRoots, FftScalar};
use core::array::from_fn;

type Kernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N]);

const fn supports_four(n: usize) -> bool {
    n.is_multiple_of(4) && n / 4 > 31 && crate::factors::is_prime(n / 4)
}

const fn height(n: usize) -> Option<usize> {
    if supports_four(n) {
        Some(4)
    } else if n.is_multiple_of(3) && n / 3 > 31 && crate::factors::is_prime(n / 3) {
        Some(3)
    } else {
        None
    }
}

#[cfg(target_arch = "x86_64")]
pub(crate) const fn supports(n: usize) -> bool {
    height(n).is_some()
}

pub(crate) const fn kernel<T: FftScalar, const N: usize, const INVERSE: bool>(
) -> Option<Kernel<T, N>> {
    match height(N) {
        Some(4) => Some(with_const!(N / 4, W => transform::<T, N, INVERSE, 4, W, { W / 2 }>)),
        Some(3) => Some(with_const!(N / 3, W => transform::<T, N, INVERSE, 3, W, { W / 2 }>)),
        _ => None,
    }
}

fn transform<
    T: FftScalar,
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
    // Twiddles of each column, in the rows of `spread`.
    let twiddles = &const {
        let all = directed::<T, N, INV>(<T as FftRoots<N>>::VALUES);
        let mut table = [[[all[0]; 4]; 2]; W];
        let mut c = 0;
        while c < W {
            let mut lane = 0;
            while lane < 4 {
                let row = spread(all[c * lane]);
                [table[c][0][lane], table[c][1][lane]] = row;
                lane += 1;
            }
            c += 1;
        }
        table
    };
    // Three rows pad the last lane. Only the live lanes reach the output.
    let rows: [Row<T>; W] = from_fn(|c| {
        let bins = butterfly::<_, N, INV, H, _>(|i| Row([input[i * W + c]; 4]));
        let row = Row(from_fn(|lane| bins[lane.min(H - 1)].0[0]));
        if c == 0 {
            row
        } else {
            row.mul_spread(&twiddles[c])
        }
    });
    let mut store = |k: usize, row: Row<T>| {
        output[k * H..(k + 1) * H].copy_from_slice(&row.0[..H]);
    };
    // Symmetric input pairs contribute to both k and W-k. Keep the
    // frequency loop rolled and read contiguous coefficients per bin.
    let roots = &const {
        let mut table = [[<T as FftRoots<N>>::VALUES[0]; HALF]; HALF];
        let mut i = 0;
        while i < HALF {
            let mut j = 0;
            while j < HALF {
                table[i][j] = <T as FftRoots<N>>::VALUES[((i + 1) * (j + 1) % W) * (N / W)];
                j += 1;
            }
            i += 1;
        }
        table
    };
    let sums: [_; HALF] = from_fn(|i| rows[i + 1] + rows[W - 1 - i]);
    let diffs: [_; HALF] = from_fn(|i| rows[i + 1] - rows[W - 1 - i]);
    store(0, sums.iter().copied().fold(rows[0], |sum, x| sum + x));
    for (i, weights) in roots.iter().enumerate() {
        let [lo, hi] = odd_pair::<_, INV, HALF>(rows[0], &sums, &diffs, weights);
        store(i + 1, lo);
        store(W - 1 - i, hi);
    }
}

#[test]
fn packed_shapes_match_supported_widths() {
    for n in 1..=crate::MAX_LEN {
        let expected = [4, 3].into_iter().find(|&h| {
            n.is_multiple_of(h)
                && matches!(
                    n / h,
                    37 | 41 | 43 | 47 | 53 | 59 | 61 | 67 | 71 | 73 | 79 | 83
                )
        });
        assert_eq!(height(n), expected, "n={n}");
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
            let root = crate::roots::scalar_twiddle::<N, INVERSE, f64>(k);
            assert!((*value - root).norm_sqr() < 1e-20);
        }
    }
    check::<148, false>();
    check::<188, true>();
    check::<111, false>();
    check::<183, true>();
}
