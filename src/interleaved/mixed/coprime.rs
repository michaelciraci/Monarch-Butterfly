//! Good-Thomas transforms composed from two coprime butterflies.
use super::{eight, five, four, from_fn, nine, odd, three, unrolled, FftRoots, MixedValue};

// Both schedules read the same logical columns, either from transposed
// tiles or from the caller's output buffer.
#[cfg_attr(not(debug_assertions), inline(always))]
pub(super) fn finish<
    V: MixedValue<Scalar: FftRoots<N>>,
    const N: usize,
    const INVERSE: bool,
    const WIDTH: usize,
>(
    at: impl Fn(usize) -> V,
) -> [V; WIDTH] {
    let seven = |values: [V; 7]| odd::<_, N, INVERSE, 7, 3>(|i| values[i]);
    match WIDTH {
        14 => compose::<_, WIDTH, 2, 7>(at, |[a, b]| [a.add(b), a.sub(b)], seven),
        21 => compose::<_, WIDTH, 3, 7>(at, |[a, b, c]| three::<_, INVERSE>(a, b, c), seven),
        24 => compose::<_, WIDTH, 3, 8>(
            at,
            |[a, b, c]| three::<_, INVERSE>(a, b, c),
            eight::<_, INVERSE>,
        ),
        28 => compose::<_, WIDTH, 4, 7>(at, four::<_, INVERSE>, seven),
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
fn compose<V: Copy, const WIDTH: usize, const A: usize, const B: usize>(
    at: impl Fn(usize) -> V,
    first: impl Fn([V; A]) -> [V; A],
    second: impl Fn([V; B]) -> [V; B],
) -> [V; WIDTH] {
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
    // Keep the input permutation inline with the first butterfly.
    let rows: [_; B] = unrolled(
        #[inline(always)]
        |b| first(unrolled(|a| at((B * a + A * b) % WIDTH))),
    );
    let bins: [_; A] = unrolled(
        #[inline(always)]
        |a| second(from_fn(|b| rows[b][a])),
    );
    unrolled(|k| bins[k % A][k % B])
}
