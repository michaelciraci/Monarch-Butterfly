//! Short odd transforms with several bins in each register.
//!
//! Every bin adds up the same symmetric pairs, so each pair is repeated across a
//! register and only the coefficients differ by lane.
use crate::butterflies::unrolled;
use crate::planner::Kernel;
use crate::roots::{Roots, from_f64};
use crate::simd::{MAX_LANES, parts_mut};
use crate::with_const::with_const;
use crate::{Complex, FftScalar, Vector};

const MAX_PAIRS: usize = 15;
const MAX_REGISTERS: usize = 8;

pub(crate) const fn supports<T: FftScalar>(n: usize) -> bool {
    n % 2 == 1
        && n >= 3
        && n / 2 <= MAX_PAIRS
        && T::Simd::LANES > 1
        && (fits(n, T::Simd::LANES) || fits(n, <T::Simd as Vector<T>>::Narrow::LANES))
}

pub(crate) fn transform<T: FftScalar, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let run = const {
        with_const!(const LEN = N; {
            const PAIRS: usize = LEN / 2;
            // Length 3 needs the narrow registers.
            if fits(N, T::Simd::LANES) {
                kernel::<T, T::Simd, N, INVERSE, PAIRS>()
            } else {
                kernel::<T, <T::Simd as Vector<T>>::Narrow, N, INVERSE, PAIRS>()
            }
        })
    };
    run(input, output)
}

/// Whether the bins fit into registers without reaching past the last one.
const fn fits(n: usize, lanes: usize) -> bool {
    let count = registers(n, lanes);
    count <= MAX_REGISTERS && count * (lanes / 2) < n
}

/// Registers for the bins from 1 to N / 2.
const fn registers(n: usize, lanes: usize) -> usize {
    (n / 2).div_ceil(lanes / 2)
}

const fn kernel<
    T: FftScalar,
    V: Vector<T>,
    const N: usize,
    const INVERSE: bool,
    const PAIRS: usize,
>() -> Kernel<T, N> {
    match registers(N, V::LANES) {
        1 => transform_pairs::<T, V, N, INVERSE, PAIRS, 1>,
        2 => transform_pairs::<T, V, N, INVERSE, PAIRS, 2>,
        3 => transform_pairs::<T, V, N, INVERSE, PAIRS, 3>,
        4 => transform_pairs::<T, V, N, INVERSE, PAIRS, 4>,
        5 => transform_pairs::<T, V, N, INVERSE, PAIRS, 5>,
        6 => transform_pairs::<T, V, N, INVERSE, PAIRS, 6>,
        7 => transform_pairs::<T, V, N, INVERSE, PAIRS, 7>,
        8 => transform_pairs::<T, V, N, INVERSE, PAIRS, 8>,
        _ => panic!("too many registers"),
    }
}

#[inline(always)]
fn transform_pairs<
    T: FftScalar,
    V: Vector<T>,
    const N: usize,
    const INVERSE: bool,
    const PAIRS: usize,
    const REGISTERS: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    const {
        assert!(N % 2 == 1);
        assert!(PAIRS == N / 2 && PAIRS <= MAX_PAIRS);
        assert!(fits(N, V::LANES));
    }
    const { assert!(REGISTERS == registers(N, V::LANES)) }
    let samples = V::LANES / 2;
    let first = V::splat_sample(&input[0]);
    let mut dc = first;
    let mut even = [first; REGISTERS];
    let mut odd = [first; REGISTERS];
    unrolled::<_, PAIRS>(
        #[inline(always)]
        |r| {
            let a = V::splat_sample(&input[r + 1]);
            let b = V::splat_sample(&input[N - 1 - r]);
            let (sum, diff) = (a + b, (a - b).swap_parts());
            dc = dc + sum;
            unrolled::<_, REGISTERS>(
                #[inline(always)]
                |i| {
                    let [cos, sin] = coefficients::<T, V, N, INVERSE>(r + 1, 1 + i * samples);
                    even[i] = sum.mul_add(cos, even[i]);
                    odd[i] = if r == 0 {
                        diff * sin
                    } else {
                        diff.mul_add(sin, odd[i])
                    };
                },
            );
        },
    );
    unrolled::<_, REGISTERS>(
        #[inline(always)]
        |i| {
            let low = even[i] + odd[i];
            let high = even[i] - odd[i];
            // Bins -k in ascending order.
            let high = high.pick(
                high,
                #[inline(always)]
                |lane| V::LANES - 2 - lane / 2 * 2 + lane % 2,
            );
            // Stores can overlap, but write the same bins.
            V::store(parts_mut(&mut output[1 + i * samples..]), low);
            V::store(parts_mut(&mut output[N - (i + 1) * samples..]), high);
        },
    );
    output[0] = dc.first_sample();
}

/// Coefficients of a pair for the bins from `bin` on, signed for the direction.
#[inline(always)]
fn coefficients<T: FftScalar, V: Vector<T>, const N: usize, const INVERSE: bool>(
    pair: usize,
    bin: usize,
) -> [V; 2] {
    const { assert!(V::LANES <= MAX_LANES) }
    let root = |lane: usize| Roots::<N>::VALUES[pair * (bin + lane / 2) % N];
    let cos: [T; MAX_LANES] = core::array::from_fn(
        #[inline(always)]
        |lane| from_f64::<T>(root(lane).re),
    );
    let sin: [T; MAX_LANES] = core::array::from_fn(
        #[inline(always)]
        |lane| {
            let sin = root(lane).im;
            from_f64::<T>(if (lane % 2 == 1) == INVERSE {
                sin
            } else {
                -sin
            })
        },
    );
    [V::load(&cos), V::load(&sin)]
}
