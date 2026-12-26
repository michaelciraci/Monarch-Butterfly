//! Three or four times a large prime, with the short transform across lanes.
use super::Row;
use crate::butterflies::{butterfly, odd_pair};
use crate::planner::Kernel;
use crate::roots::{directed, spread};
use crate::{Complex, FftRoots, FftScalar};
use core::array::from_fn;

pub(crate) const fn kernel<T: FftScalar, const N: usize, const INVERSE: bool>() -> Kernel<T, N> {
    match N {
        141 => transform::<T, N, INVERSE, 3, 47, 23>,
        177 => transform::<T, N, INVERSE, 3, 59, 29>,
        188 => transform::<T, N, INVERSE, 4, 47, 23>,
        _ => panic!("unexpected packed length"),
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
    // With three rows, the last lane is padding.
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
    // Symmetric input pairs contribute to both k and W - k.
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
fn selected_kernels_preserve_bin_order() {
    fn check<const N: usize, const INVERSE: bool>() {
        let run = const { kernel::<f64, N, INVERSE>() };
        let mut input = [Complex::new(0.0, 0.0); N];
        input[1] = Complex::new(1.0, 0.0);
        let mut output = [Complex::new(0.0, 0.0); N];
        run(&input, &mut output);
        for (k, value) in output.iter().enumerate() {
            let root = crate::roots::scalar_twiddle::<N, INVERSE, f64>(k);
            assert!((*value - root).norm_sqr() < 1e-20);
        }
    }
    check::<141, false>();
    check::<141, true>();
    check::<177, false>();
    check::<177, true>();
    check::<188, false>();
    check::<188, true>();
}
