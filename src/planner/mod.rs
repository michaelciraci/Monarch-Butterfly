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
//! | prime, from 37 | `Rader` or `Cyclic`, depending on the CPU and factors of N - 1 |
//!
//! `tuning.rs` and `tests.rs` list the exceptions.
use crate::butterflies::{self, has_butterfly};
use crate::factors::{is_prime, largest_factor};
use crate::primes::{Rader, broadcast, cyclic};
use crate::tuning::{prefer_staged, prime_route, sse2_packed};
use crate::{Complex, FftScalar, MAX_LEN, Vector, staged, two_pass};

#[cfg(test)]
mod tests;

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub(crate) enum Route {
    Identity,
    /// Several bins in each register.
    Broadcast,
    Butterfly,
    TwoPass,
    Staged,
    Packed,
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
    if n > MAX_LEN {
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
    } else if sse2_packed(n, lanes, scalar) {
        Route::Packed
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
        Route::Packed => packed::<N, INVERSE, T>,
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
    use crate::tuning::PADDED_RADER;
    use crate::with_const::with_const;
    let run: fn(F, &mut [Complex<T>; N]) = const {
        match route::<T>(N) {
            Route::Rader => with_const!(const P = N; Rader::<N, INVERSE>::convolve::<T, { P - 1 }>),
            Route::PaddedRader => Rader::<N, INVERSE>::convolve::<T, PADDED_RADER>,
            Route::Cyclic => {
                |read, out| cyclic::run::<T, N, INVERSE>(read, out, T::cyclic_roots::<N>())
            }
            // Short prime columns can still use a butterfly or a broadcast kernel.
            _ => |read, out| {
                let samples: [_; N] = core::array::from_fn(|r| *read(r));
                crate::transform::<N, INVERSE, T>(&samples, out);
            },
        }
    };
    run(input, output)
}

pub(crate) const fn prime_in_place<T: FftScalar, const N: usize>() -> fn(&mut [Complex<T>; N]) {
    use crate::tuning::PADDED_RADER;
    use crate::with_const::with_const;
    match route::<T>(N) {
        Route::Rader => with_const!(const P = N; Rader::<N, false>::in_place::<T, { P - 1 }>),
        Route::PaddedRader => Rader::<N, false>::in_place::<T, PADDED_RADER>,
        _ => |data| {
            let input = *data;
            crate::transform::<N, false, T>(&input, data);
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

// Not inlined by hand. LLVM decides.
fn packed<const N: usize, const INVERSE: bool, T: FftScalar>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let run = const { two_pass::packed::kernel::<T, N, INVERSE>() };
    run(input, output)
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
