//! Chooses the kernel for every length at compile time.
use crate::butterflies::{self, has_butterfly};
use crate::factors::{Below, is_prime, largest_factor};
use crate::primes::{Column, Rader, broadcast, cyclic, padded_len};
use crate::simd::{ARM, X86};
use crate::with_const::with_const;
use crate::{Complex, FftScalar, MAX_TUNED_LEN, Vector, staged, two_pass};

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(crate) enum Route {
    Identity,
    /// Several bins in each register.
    Broadcast,
    Butterfly,
    TwoPass,
    Staged,
    /// A cyclic convolution of length N - 1.
    Rader,
    /// The same, padded to a faster length.
    PaddedRader,
    /// A direct sum with compact tables.
    Cyclic,
}

/// The shortest prime where Rader beats the direct sum, from timings.
const RADER_MIN: usize = match (X86, crate::simd::X86_FMA) {
    (true, false) => 37,
    (true, true) => 53,
    _ => 61,
};
/// The same for padded Rader.
const PADDED_RADER_MIN: usize = 167;

impl Route {
    /// The first arm that applies wins.
    const fn new<T: FftScalar>(n: usize) -> Self {
        let lanes = T::Simd::LANES;
        let sse2_f32 = X86 && lanes == 4 && size_of::<T>() == 4;
        let prime = is_prime(n);
        let factor = largest_factor(n);

        match n {
            0 => panic!("FFT length must be at least 1"),
            1 => Self::Identity,
            _ if n > MAX_TUNED_LEN => {
                assert!(
                    staged::Plan::try_new(n, staged::lanes::<T>(n), size_of::<Complex<T>>())
                        .is_some(),
                    "unsupported FFT length: the planner cannot handle this combination of prime factors"
                );
                Self::Staged
            }

            // Short lengths.
            2 | 4 | 6 => Self::Butterfly,
            _ if (prime || n == 9) && broadcast::supports::<T>(n) => Self::Broadcast,
            // Two short butterflies beat one long one.
            8 | 16 | 25 | 28 if lanes == 2 => Self::TwoPass,
            _ if lanes <= 2 && has_butterfly(n) => Self::Butterfly,

            // Primes. Plain Rader is slow if (n - 1) / 2 is prime too.
            _ if prime && n >= RADER_MIN && !is_prime(n / 2) => Self::Rader,
            _ if prime && (X86 || ARM) && n >= PADDED_RADER_MIN => Self::PaddedRader,
            _ if prime => Self::Cyclic,

            // Composites.
            _ if lanes == 1 || !has_butterfly(factor) => Self::Staged,
            // Three passes beat two here.
            128 if ARM && lanes == 2 => Self::Staged,
            _ if sse2_f32 && factor >= 29 => Self::Staged,
            _ => Self::TwoPass,
        }
    }
}

pub(crate) type Kernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N]);

// Selected in a const block: the other arms would fail their const asserts for this N.
pub(crate) const fn kernel<const N: usize, const INVERSE: bool, T: FftScalar>() -> Kernel<T, N> {
    match Route::new::<T>(N) {
        Route::Identity => identity::<N, T>,
        Route::Broadcast => broadcast::transform::<T, N, INVERSE>,
        Route::Butterfly => butterflies::transform::<T, N, INVERSE>,
        Route::TwoPass => two_pass::transform::<T, N, INVERSE>,
        Route::Staged => staged::transform::<T, N, INVERSE>,
        Route::Rader | Route::PaddedRader | Route::Cyclic => prime_transform::<T, N, INVERSE>,
    }
}

#[inline(always)]
pub(crate) fn prime_transform<T: FftScalar, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    prime_column::<T, N, INVERSE, N>(Column::new(input, 0), output)
}

#[inline(always)]
pub(crate) fn prime_column<T: FftScalar, const N: usize, const INVERSE: bool, const LEN: usize>(
    input: Column<'_, T, N, LEN>,
    output: &mut [Complex<T>; N],
) {
    let run: fn(Column<'_, T, N, LEN>, &mut [Complex<T>; N]) = const {
        match Route::new::<T>(N) {
            Route::Rader => {
                with_const!(const P = N; {
                    const COUNT: usize = P - 1;
                    Rader::<N, INVERSE>::convolve::<T, LEN, COUNT, COUNT>
                })
            }
            Route::PaddedRader => {
                with_const!(const P = N;
                    Rader::<N, INVERSE>::convolve::<T, LEN, { P - 1 }, { padded_len(P) }>)
            }
            Route::Cyclic => {
                with_const!(const P = N; cyclic::transform::<T, N, INVERSE, LEN, { P / 2 }>)
            }
            // Short columns of a staged transform.
            Route::Butterfly | Route::Broadcast => |column, out| {
                let samples: [_; N] = core::array::from_fn(|r| *column.get(Below::new(r)));
                let run = const { kernel::<N, INVERSE, T>() };
                run(&samples, out);
            },
            _ => panic!("not a prime length"),
        }
    };
    run(input, output)
}

fn identity<const N: usize, T: FftScalar>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
    *output = *input;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tuning::sse2_single;

    #[test]
    fn every_route_supports_its_lengths() {
        fn check<T: FftScalar>() {
            for n in 1..=MAX_TUNED_LEN {
                let supported = match Route::new::<T>(n) {
                    Route::Identity => n == 1,
                    Route::Broadcast => broadcast::supports::<T>(n),
                    Route::Butterfly => has_butterfly(n),
                    Route::TwoPass => (2..n)
                        .any(|h| n.is_multiple_of(h) && has_butterfly(h) && has_butterfly(n / h)),
                    Route::Staged => {
                        staged::Plan::try_new(n, staged::lanes::<T>(n), size_of::<Complex<T>>())
                            .is_some()
                    }
                    Route::Rader | Route::PaddedRader | Route::Cyclic => n >= 37 && is_prime(n),
                };
                assert!(supported, "{} {n}", core::any::type_name::<T>());
            }
            assert_eq!(Route::new::<T>(MAX_TUNED_LEN + 1), Route::Staged);
        }
        check::<f32>();
        check::<f64>();
    }

    #[test]
    fn single_column_scope() {
        for n in 1..=MAX_TUNED_LEN {
            assert!(!sse2_single(n, 4));
            assert!(!sse2_single(n, 8));
            assert_eq!(sse2_single(n, 2), X86 && n > 64 && n != 128);
        }
    }
}
