//! Experimental two-pass transform for composites outside the mixed catalogue.
use super::{butterfly, five, from_fn, scalar_twiddle, Complex, FftRoots, Row};

type Kernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N]);

// For N <= 200 the remaining composites have a large prime factor or
// a factor of 25. Resolve the array sizes before instantiating either pass.
const fn width(n: usize) -> usize {
    let plan = crate::factorize(n);
    if plan.len < 2 {
        return 0;
    }
    let largest = plan.factors[plan.len - 1];
    if largest > 31 {
        largest
    } else if n.is_multiple_of(25) {
        25
    } else {
        0
    }
}

pub(crate) const fn kernel<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
) -> Option<Kernel<T, N>> {
    macro_rules! widths {
        ($($w:literal),*) => {
            const {
                match width(N) {
                    $($w => select::<T, N, INVERSE, $w, { $w / 2 }>(),)*
                    _ => None,
                }
            }
        };
    }
    widths!(25, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
}

const fn select<
    T: FftRoots<N>,
    const N: usize,
    const INV: bool,
    const W: usize,
    const HALF: usize,
>() -> Option<Kernel<T, N>> {
    Some(match N / W {
        2 => transform::<T, N, INV, 2, W, HALF>,
        3 => transform::<T, N, INV, 3, W, HALF>,
        4 => transform::<T, N, INV, 4, W, HALF>,
        5 => transform::<T, N, INV, 5, W, HALF>,
        7 => transform::<T, N, INV, 7, W, HALF>,
        _ => return None,
    })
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
    // Each lane holds an independent W-point transform after the transpose.
    for start in (0..H).step_by(4) {
        let count = (H - start).min(4);
        let rows: [Row<T>; W] = from_fn(|c| {
            let bins = butterfly::<_, N, INV, H, _>(|i| Row([input[i * W + c]; 4]));
            Row(from_fn(|lane| bins[start + lane.min(count - 1)].0[0])).twiddle::<N, INV>(c, start)
        });
        let mut store = |k: usize, row: Row<T>| {
            let offset = k * H + start;
            output[offset..offset + count].copy_from_slice(&row.0[..count]);
        };
        if W == 25 {
            let columns: [[Row<T>; 5]; 5] = from_fn(|c| {
                let bins = five::<_, N, INV>(from_fn(|i| rows[i * 5 + c]));
                from_fn(|i| bins[i].mul_roots([scalar_twiddle::<N, INV, T>(i * c * (N / 25)); 4]))
            });
            super::unrolled::<(), 5>(|i| {
                let bins = five::<_, N, INV>(from_fn(|c| columns[c][i]));
                for (j, bin) in bins.into_iter().enumerate() {
                    store(j * 5 + i, bin);
                }
            });
        } else {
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
    }
}
