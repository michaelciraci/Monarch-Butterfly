//! Chooses the kernel for every length at compile time.
//!
//! The largest prime factor P decides almost everything up to 200. The first row
//! that applies wins:
//!
//! | N | Route |
//! |---|---|
//! | 1 | `Identity` |
//! | 9, and primes up to 31 | `Broadcast`, if a register holds enough bins |
//! | 2, 4, 6, and up to 31 if a register holds one sample or less | `Butterfly` |
//! | other composite, P up to 31 | `TwoPass`, or `Staged` without vectors |
//! | composite, P from 37 | `Staged` |
//! | prime, from 37 | `Rader`, `PaddedRader` or `Cyclic`, see `prime_route` |
//!
//! `tuning.rs` and the tests below list the exceptions.
use crate::butterflies::{self, has_butterfly};
use crate::factors::{is_prime, largest_factor};
use crate::primes::{Rader, broadcast, cyclic};
use crate::tuning::{prefer_staged, prime_route};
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

const fn route<T: FftScalar>(n: usize) -> Route {
    let lanes = T::Simd::LANES;
    let scalar = size_of::<T>();
    assert!(n >= 1, "FFT length must be at least 1");
    if n > MAX_TUNED_LEN {
        assert!(
            staged::plan(n, staged::lanes::<T>(n), size_of::<Complex<T>>()).is_some(),
            "unsupported FFT length: a few above 44,000 with several large prime factors are missing"
        );
        return Route::Staged;
    }
    if n == 1 {
        return Route::Identity;
    }
    let p = largest_factor(n);
    if (n == p || n == 9) && broadcast::supports::<T>(n) {
        Route::Broadcast
    } else if prefer_butterfly(n, lanes) {
        Route::Butterfly
    } else if n == p {
        prime_route(n)
    } else if lanes == 1 || p >= 37 || prefer_staged(n, p, lanes, scalar) {
        Route::Staged
    } else {
        Route::TwoPass
    }
}

pub(crate) type Kernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N]);

// Selected in a const block, so that only one function is compiled.
pub(crate) const fn kernel<const N: usize, const INVERSE: bool, T: FftScalar>() -> Kernel<T, N> {
    match route::<T>(N) {
        Route::Identity => identity::<N, T>,
        Route::Broadcast => broadcast::run::<T, N, INVERSE>,
        Route::Butterfly => butterflies::transform::<T, N, INVERSE>,
        Route::TwoPass => two_pass::apply::<T, N, INVERSE>,
        Route::Staged => staged::<N, INVERSE, T>,
        Route::Rader | Route::PaddedRader | Route::Cyclic => {
            |input, output| prime::<T, N, INVERSE, _>(|i| &input[i], output)
        }
    }
}

/// Read either a contiguous prime transform or a column of a staged transform.
#[inline(always)]
pub(crate) fn prime<
    'a,
    T: FftScalar,
    const N: usize,
    const INVERSE: bool,
    F: Fn(usize) -> &'a Complex<T>,
>(
    input: F,
    output: &mut [Complex<T>; N],
) {
    let run: fn(F, &mut [Complex<T>; N]) = const {
        match route::<T>(N) {
            Route::Rader => with_const!(const P = N; Rader::<N, INVERSE>::convolve::<T, { P - 1 }>),
            // Fast lengths from 2 * N - 3 on.
            Route::PaddedRader if N <= 169 => Rader::<N, INVERSE>::convolve::<T, 336>,
            Route::PaddedRader => Rader::<N, INVERSE>::convolve::<T, 384>,
            Route::Cyclic => {
                |read, out| cyclic::run::<T, N, INVERSE>(read, out, T::cyclic_roots::<N>())
            }
            // Short prime columns can still use a butterfly or a broadcast kernel.
            _ => |read, out| {
                let samples: [_; N] = core::array::from_fn(|r| *read(r));
                let run = const { kernel::<N, INVERSE, T>() };
                run(&samples, out);
            },
        }
    };
    run(input, output)
}

pub(crate) const fn prime_in_place<T: FftScalar, const N: usize>() -> fn(&mut [Complex<T>; N]) {
    match route::<T>(N) {
        Route::Rader => with_const!(const P = N; Rader::<N, false>::in_place::<T, { P - 1 }>),
        Route::PaddedRader if N <= 169 => Rader::<N, false>::in_place::<T, 336>,
        Route::PaddedRader => Rader::<N, false>::in_place::<T, 384>,
        _ => |data| {
            let input = *data;
            let run = const { kernel::<N, false, T>() };
            run(&input, data);
        },
    }
}

fn identity<const N: usize, T: FftScalar>(input: &[Complex<T>; N], output: &mut [Complex<T>; N]) {
    *output = *input;
}

#[inline(always)]
fn staged<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    staged::transform::<T, N, INVERSE>(input, output)
}

/// Whether one butterfly runs the whole length without wasting lanes.
const fn prefer_butterfly(n: usize, lanes: usize) -> bool {
    matches!(n, 2 | 4 | 6)
        || match lanes {
            1 => has_butterfly(n),
            2 => has_butterfly(n) && n >= 10 && n != 16 && (n <= 24 || is_prime(n)),
            _ => false,
        }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tuning::sse2_single;

    const X86: bool = cfg!(target_arch = "x86_64");
    const ARM: bool = cfg!(target_arch = "aarch64");
    const AVX: bool = cfg!(target_feature = "avx");
    const FMA: bool = crate::simd::X86_FMA;

    /// The table at the top of this file.
    fn pattern(n: usize, lanes: usize) -> Route {
        let p = largest_factor(n);
        if n == 1 {
            return Route::Identity;
        }
        // The longest prime whose bins fit in eight registers.
        let broadcast = match lanes {
            1 => 0,
            2 => 17,
            _ => 31,
        };
        if (n == 9 && lanes > 1) || (n == p && n > 2 && n <= broadcast) {
            return Route::Broadcast;
        }
        if matches!(n, 2 | 4 | 6)
            || lanes == 1 && has_butterfly(n)
            || lanes == 2 && matches!(n, 10 | 12 | 14 | 15 | 18 | 19 | 20 | 21 | 23 | 24 | 29 | 31)
        {
            return Route::Butterfly;
        }
        if n != p {
            return if p >= 37 || lanes == 1 {
                Route::Staged
            } else {
                Route::TwoPass
            };
        }
        let first = if FMA {
            53
        } else if X86 {
            37
        } else {
            61
        };
        if n >= first && !is_prime((n - 1) / 2) {
            Route::Rader
        } else if n >= 167 && (X86 || ARM) {
            Route::PaddedRader
        } else {
            Route::Cyclic
        }
    }

    /// Exceptions to `pattern`, based on timings.
    fn exception(n: usize, double: bool) -> Option<Route> {
        match n {
            128 if ARM && double => Some(Route::Staged),
            58 | 62 | 87 | 93 | 116 | 124 | 145 | 155 | 174 | 186 if X86 && !AVX && !double => {
                Some(Route::Staged)
            }
            _ => None,
        }
    }

    #[test]
    fn routes_follow_the_pattern() {
        fn check<T: FftScalar>() {
            let name = core::any::type_name::<T>();
            for n in 1..=MAX_TUNED_LEN {
                let usual = pattern(n, T::Simd::LANES);
                let exception = exception(n, size_of::<T>() == 8);
                assert_ne!(
                    exception,
                    Some(usual),
                    "{name} length {n} is no longer an exception"
                );
                assert_eq!(
                    route::<T>(n),
                    exception.unwrap_or(usual),
                    "{name} length {n}"
                );
            }
            assert_eq!(route::<T>(MAX_TUNED_LEN + 1), Route::Staged);
        }
        check::<f32>();
        check::<f64>();
    }

    #[test]
    fn single_column_scope() {
        for n in 1..=MAX_TUNED_LEN {
            assert!(!sse2_single(n, 4) && !sse2_single(n, 8));
            assert_eq!(sse2_single(n, 2), X86 && n > 64 && n != 128);
        }
    }
}
