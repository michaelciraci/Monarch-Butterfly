//! Good-Thomas second passes composed from two coprime butterflies.
use super::{collect, columns, five, four, from_fn, nine, three, unrolled, Complex, FftRoots, Row};

#[cfg_attr(not(debug_assertions), inline(always))]
pub(super) fn apply<T: FftRoots<N>, const N: usize, const INVERSE: bool, const WIDTH: usize>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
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
            finish::<_, N, INVERSE, WIDTH>(at)
        },
    ))
}

// Both schedules read the same logical columns, either from transposed
// tiles or from the caller's output buffer.
#[cfg_attr(not(debug_assertions), inline(always))]
pub(super) fn finish<T: FftRoots<N>, const N: usize, const INVERSE: bool, const WIDTH: usize>(
    at: impl Fn(usize) -> Row<T>,
) -> [Row<T>; WIDTH] {
    match WIDTH {
        15 => compose::<_, WIDTH, 3, 5>(
            at,
            |[a, b, c]| three::<_, INVERSE>(a, b, c),
            five::<_, N, INVERSE>,
        ),
        18 => compose::<_, WIDTH, 2, 9>(
            at,
            |[a, b]| [a.add(b), a.sub(b)],
            // A bare function item leaves the Fn shim out of line on ARM.
            #[inline(always)]
            |values| nine::<_, N, INVERSE>(values),
        ),
        20 => compose::<_, WIDTH, 4, 5>(at, four::<_, INVERSE>, five::<_, N, INVERSE>),
        _ => unreachable!(),
    }
}

#[inline(always)]
fn compose<T: Copy, const WIDTH: usize, const A: usize, const B: usize>(
    at: impl Fn(usize) -> Row<T>,
    first: impl Fn([Row<T>; A]) -> [Row<T>; A],
    second: impl Fn([Row<T>; B]) -> [Row<T>; B],
) -> [Row<T>; WIDTH] {
    assert_eq!(WIDTH, A * B);
    const {
        // Only coprime factors visit every input and output exactly once.
        let (mut a, mut b) = (A, B);
        while b != 0 {
            (a, b) = (b, a % b);
        }
        assert!(a == 1);
    }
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
}
