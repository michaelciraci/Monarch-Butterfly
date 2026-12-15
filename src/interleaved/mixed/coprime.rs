//! Good-Thomas second passes composed from two coprime butterflies.
use super::{collect, columns, from_fn, unrolled, Complex, FftRoots, Row};

#[cfg_attr(not(debug_assertions), inline(always))]
pub(super) fn apply<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const WIDTH: usize,
    const A: usize,
    const B: usize,
>(
    input: &[Complex<T>; N],
    first: impl Fn([Row<T>; A]) -> [Row<T>; A] + Copy,
    second: impl Fn([Row<T>; B]) -> [Row<T>; B] + Copy,
) -> [Complex<T>; N] {
    const {
        assert!(WIDTH == A * B);
        assert!(WIDTH > 12 && WIDTH <= 20);
        // Only coprime factors visit every input and output exactly once.
        let (mut a, mut b) = (A, B);
        while b != 0 {
            (a, b) = (b, a % b);
        }
        assert!(a == 1);
    }
    // Anchor the last tile at the right edge. A partial tile overlaps
    // its neighbor, so use the same start for loading and indexing.
    let start = |tile: usize| (4 * tile).min(WIDTH - 4);
    // Width 15 consumes four tiles. Its unused fifth tile duplicates the last.
    let tiles: [_; 5] = unrolled(
        #[inline(always)]
        |i| columns::<_, N, INVERSE>(input, WIDTH, start(i)),
    );
    collect(unrolled(
        #[inline(always)]
        |group| {
            let at = |i: usize| tiles[i / 4][group][i - start(i / 4)];
            // n = B*a + A*b (mod WIDTH). Each bin k uses (k mod A, k mod B).
            let rows: [_; B] = unrolled(
                #[inline(always)]
                |b| first(from_fn(|a| at((B * a + A * b) % WIDTH))),
            );
            let bins: [_; A] = unrolled(
                #[inline(always)]
                |a| second(from_fn(|b| rows[b][a])),
            );
            from_fn::<_, WIDTH, _>(|k| bins[k % A][k % B])
        },
    ))
}
