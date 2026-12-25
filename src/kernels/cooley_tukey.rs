//! Mixed-radix transforms, one sample at a time. Vector targets only use this
//! for lengths 2 and 4, which are too short to fill a vector. Other targets
//! use it for every length that is not prime.
use super::{CooleyBuffer, PrimeButterfly, Split};
use crate::factors::factorize;
use crate::interleaved::{butterfly, unrolled};
use crate::simd::{ComplexVector, Pack};
use crate::{scalar_twiddle, FftRoots, ScalarBackend};
use core::array::from_fn;

pub(crate) struct CooleyTukey<const N: usize, const INVERSE: bool>;

const MAX_STAGES: usize = 6;

/// The radix of each stage, then ones. Large radices go first because the
/// first stage has no twiddles.
const fn radices(n: usize) -> [usize; MAX_STAGES] {
    let plan = factorize(n);
    let mut radices = [1; MAX_STAGES];
    let mut count = 0;
    let mut i = plan.len;
    while i > 0 {
        i -= 1;
        let mut radix = plan.factors[i];
        // Factors ascend. Pair equal ones into radix 9, and into at most two
        // of radix 4 to limit the live values in the later stages.
        let paired = i > 0 && plan.factors[i - 1] == radix;
        if paired && (radix == 3 || radix == 2 && (count < 2 || radices[count - 2] != 4)) {
            radix *= radix;
            i -= 1;
        }
        radices[count] = radix;
        count += 1;
    }
    radices
}

impl<const N: usize, const INVERSE: bool> CooleyTukey<N, INVERSE> {
    const RADICES: [usize; MAX_STAGES] = radices(N);
    /// Length of the transforms that each stage completes.
    const LENGTHS: [usize; MAX_STAGES] = {
        let mut lengths = Self::RADICES;
        let mut i = 1;
        while i < MAX_STAGES {
            lengths[i] *= lengths[i - 1];
            i += 1;
        }
        lengths
    };

    /// The input at each position before the first stage: the digits of the
    /// position, one per stage, in reverse.
    const DIGIT_REVERSED: [usize; N] = {
        let mut indices = [0; N];
        let mut i = 0;
        while i < N {
            let mut rest = i;
            let mut stage = 0;
            while stage < MAX_STAGES {
                let radix = Self::RADICES[stage];
                indices[i] = indices[i] * radix + rest % radix;
                rest /= radix;
                stage += 1;
            }
            i += 1;
        }
        indices
    };

    /// Combines groups of `R` transforms into transforms of length `len`.
    #[inline(always)]
    fn stage<T: FftRoots<N>, const R: usize>(data: &mut Split<T, N>, len: usize) {
        let columns = len / R;
        for start in (0..N).step_by(len) {
            for column in 0..columns {
                let at = |row| start + column + row * columns;
                // With `from_fn` or a loop in place of `unrolled`, LLVM left
                // some stages scalar and lengths such as 32 took twice as long.
                let rows: [Pack<T, ScalarBackend<T>>; R] = unrolled(|row| {
                    let x = Pack::new(
                        ScalarBackend(data.re[at(row)]),
                        ScalarBackend(data.im[at(row)]),
                    );
                    if row == 0 || columns == 1 {
                        return x;
                    }
                    x.mul_root(scalar_twiddle::<N, INVERSE, T>(row * column * (N / len)))
                });
                let bins = butterfly::<_, N, INVERSE, R, _>(|row| rows[row]);
                unrolled::<_, R>(|row| {
                    data.re[at(row)] = bins[row].re.0;
                    data.im[at(row)] = bins[row].im.0;
                });
            }
        }
    }

    #[inline(always)]
    pub(crate) fn split<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        let mut data = Split {
            re: from_fn(|i| input.re[Self::DIGIT_REVERSED[i]]),
            im: from_fn(|i| input.im[Self::DIGIT_REVERSED[i]]),
        };
        // Stable Rust needs literal radices.
        macro_rules! stages {
            ($($stage:literal)*) => {$(
                let len = const { Self::LENGTHS[$stage] };
                match const { Self::RADICES[$stage] } {
                    1 => {}
                    2 => Self::stage::<T, 2>(&mut data, len),
                    3 => Self::stage::<T, 3>(&mut data, len),
                    4 => Self::stage::<T, 4>(&mut data, len),
                    5 => Self::stage::<T, 5>(&mut data, len),
                    7 => Self::stage::<T, 7>(&mut data, len),
                    9 => Self::stage::<T, 9>(&mut data, len),
                    11 => Self::stage::<T, 11>(&mut data, len),
                    13 => Self::stage::<T, 13>(&mut data, len),
                    prime => {
                        // Only one factor can be this large, so it comes first.
                        assert!($stage == 0);
                        let mut buffer = CooleyBuffer::from_split(data);
                        for start in (0..N).step_by(prime) {
                            PrimeButterfly::<T, N, INVERSE>::combine_in_place::<T::Simd>(
                                &mut buffer,
                                start,
                                prime,
                            );
                        }
                        data = buffer.into_split();
                    }
                }
            )*};
        }
        stages!(0 1 2 3 4 5);
        data
    }
}

#[test]
fn stages_cover_every_length() {
    for n in 1..=crate::MAX_LEN {
        let radices = radices(n);
        assert_eq!(radices.iter().product::<usize>(), n);
        assert!(radices[1..].iter().all(|&radix| radix <= 13), "length {n}");
    }
    assert_eq!(radices(128), [4, 4, 2, 2, 2, 1]);
    assert_eq!(radices(180), [5, 9, 4, 1, 1, 1]);
}

// The planner only reaches the longer lengths on targets without vectors.
#[test]
fn matches_the_definition() {
    use crate::Complex;
    fn check<const N: usize, const INVERSE: bool>() {
        let input: [_; N] = from_fn(|i| Complex::new((i % 7) as f64, (i % 11) as f64));
        let mut output = input;
        CooleyTukey::<N, INVERSE>::split(Split::from_complex(&input)).write_complex(&mut output);
        for (k, bin) in output.iter().enumerate() {
            let expected: Complex<f64> = (0..N)
                .map(|i| input[i] * scalar_twiddle::<N, INVERSE, f64>(i * k))
                .sum();
            assert!((bin - expected).norm() < 1e-9, "N={N}, bin {k}");
        }
    }
    macro_rules! check {
        ($($n:literal)*) => { $(check::<$n, false>(); check::<$n, true>();)* };
    }
    check!(2 4 8 16 32 64 128 12 25 49 81 96 121 162 169 180 192 194);
}
