//! Short odd transforms with several bins in each register.
//!
//! Every register of bins needs the same sums: the first sample, plus one
//! multiple of the sum and the difference of each symmetric pair. So the pairs
//! are repeated across a register, and only the coefficients differ by lane.
use crate::butterflies::unrolled;
use crate::planner::Kernel;
use crate::roots::{Roots, round};
use crate::{Complex, FftScalar, SimdBackend};

const MAX_PAIRS: usize = 15;
const MAX_LANES: usize = 8;
/// Enough for every length up to 31, unless registers hold one sample.
const MAX_REGISTERS: usize = 8;

/// Registers for the bins from 1 to N / 2.
const fn registers(n: usize, lanes: usize) -> usize {
    (n / 2).div_ceil(lanes / 2)
}

/// Whether the bins fit into registers with this many lanes. None of them may
/// reach past the last bin.
const fn fits(n: usize, lanes: usize) -> bool {
    let count = registers(n, lanes);
    count <= MAX_REGISTERS && count * (lanes / 2) < n
}

/// Whether this kernel can run length n.
pub(crate) const fn supports<T: FftScalar>(n: usize) -> bool {
    n % 2 == 1
        && n >= 3
        && n / 2 <= MAX_PAIRS
        && T::Simd::LANES > 1
        && (fits(n, T::Simd::LANES) || fits(n, <T::Simd as SimdBackend<T>>::Narrow::LANES))
}

pub(crate) fn run<T: FftScalar, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    // Three samples do not fill a register of four.
    let run = const {
        if fits(N, T::Simd::LANES) {
            kernel::<T, T::Simd, N, INVERSE>()
        } else {
            kernel::<T, <T::Simd as SimdBackend<T>>::Narrow, N, INVERSE>()
        }
    };
    run(input, output)
}

const fn kernel<T: FftScalar, V: SimdBackend<T>, const N: usize, const INVERSE: bool>()
-> Kernel<T, N> {
    match registers(N, V::LANES) {
        1 => transform::<T, V, N, INVERSE, 1>,
        2 => transform::<T, V, N, INVERSE, 2>,
        3 => transform::<T, V, N, INVERSE, 3>,
        4 => transform::<T, V, N, INVERSE, 4>,
        5 => transform::<T, V, N, INVERSE, 5>,
        6 => transform::<T, V, N, INVERSE, 6>,
        7 => transform::<T, V, N, INVERSE, 7>,
        8 => transform::<T, V, N, INVERSE, 8>,
        _ => panic!("too many registers"),
    }
}

/// Coefficients of a pair for the samples of bins from `bin` on. A turn swaps
/// the parts of each difference, and the sines include its signs.
#[inline(always)]
fn coefficients<T: FftScalar, V: SimdBackend<T>, const N: usize, const INVERSE: bool>(
    pair: usize,
    bin: usize,
) -> [V; 2] {
    const { assert!(V::LANES <= MAX_LANES) }
    let root = |lane: usize| Roots::<N>::VALUES[pair * (bin + lane / 2) % N];
    let cos: [T; MAX_LANES] = core::array::from_fn(
        #[inline(always)]
        |lane| round::<T>(root(lane).re),
    );
    let sin: [T; MAX_LANES] = core::array::from_fn(
        #[inline(always)]
        |lane| {
            let sin = root(lane).im;
            round::<T>(if (lane % 2 == 1) == INVERSE {
                sin
            } else {
                -sin
            })
        },
    );
    // SAFETY: Both arrays hold at least one register.
    unsafe { [V::load(cos.as_ptr()), V::load(sin.as_ptr())] }
}

#[inline(always)]
fn transform<
    T: FftScalar,
    V: SimdBackend<T>,
    const N: usize,
    const INVERSE: bool,
    const R: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    const { assert!(N % 2 == 1 && N / 2 <= MAX_PAIRS && fits(N, V::LANES)) }
    const { assert!(R == registers(N, V::LANES)) }
    let samples = V::LANES / 2;
    let first = V::splat_sample(&input[0]);
    let mut dc = first;
    let mut even = [first; R];
    let mut odd = [first; R];
    unrolled::<_, MAX_PAIRS>(
        #[inline(always)]
        |r| {
            if r >= N / 2 {
                return;
            }
            let a = V::splat_sample(&input[r + 1]);
            let b = V::splat_sample(&input[N - 1 - r]);
            let (sum, diff) = (a + b, (a - b).swap_parts());
            dc = dc + sum;
            unrolled::<_, R>(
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
    let ptr = output.as_mut_ptr();
    unrolled::<_, R>(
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
            // Lanes past bin N / 2 hold the next bins, so stores that overlap
            // agree up to rounding.
            // SAFETY: `fits` keeps 1 + R * samples within N, and Complex<T> is
            // a repr(C) pair.
            unsafe {
                V::store(ptr.add(1 + i * samples).cast(), low);
                V::store(ptr.add(N - (i + 1) * samples).cast(), high);
            }
        },
    );
    output[0] = dc.first_sample();
}
