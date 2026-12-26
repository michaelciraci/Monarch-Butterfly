use super::*;
use crate::factors::largest_factor;
extern crate std;
use std::{vec, vec::Vec};

const X86: bool = cfg!(target_arch = "x86_64");
const ARM: bool = cfg!(target_arch = "aarch64");
const AVX: bool = cfg!(target_feature = "avx");
const FMA: bool = crate::simd::USE_FMA;

// The forward and inverse routes of lengths 1 to 200.
macro_rules! routes {
    ($t:ty) => {
        routes!(@tens $t, 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19)
    };
    (@tens $t:ty, $($tens:literal)*) => {
        [$(routes!(@ones $t, $tens, 1 2 3 4 5 6 7 8 9 10)),*].concat()
    };
    (@ones $t:ty, $tens:literal, $($ones:literal)*) => {
        [$([
            const { route::<{ 10 * $tens + $ones }, false, $t>() },
            const { route::<{ 10 * $tens + $ones }, true, $t>() },
        ]),*]
    };
}

/// The pattern described at the top of `planner.rs`.
fn pattern(n: usize, lanes: usize) -> Route {
    let p = largest_factor(n);
    // The longest prime whose bins fit in six registers.
    let broadcast = match lanes {
        2 => 13,
        4 => 23,
        _ => 31,
    };
    if n == 9 || n == p && n <= broadcast {
        return Route::Broadcast;
    }
    // One butterfly of whole samples.
    if lanes == 2 && matches!(n, 10 | 12 | 14 | 15 | 18 | 20 | 21 | 24) {
        return Route::DirectRow;
    }
    if n != p {
        return if p >= 37 {
            Route::Staged
        } else {
            Route::TwoPass
        };
    }
    let first = if ARM {
        61
    } else if FMA {
        53
    } else {
        37
    };
    if n < 37 {
        Route::SplitPrime
    } else if n >= first && !is_prime((n - 1) / 2) {
        Route::Rader
    } else {
        Route::Cyclic
    }
}

/// The measured exceptions to `pattern`, for f32 and f64.
fn exceptions() -> [Vec<(Route, &'static [usize])>; 2] {
    use Route::*;
    if ARM {
        [vec![(Staged, &[145, 155, 174, 186])], vec![]]
    } else if FMA {
        [vec![], vec![(Cyclic, &[31])]]
    } else if AVX {
        let single = vec![(PaddedRader, &[167, 179][..])];
        let mut double = single.clone();
        double.push((Cyclic, &[29, 31]));
        [single, double]
    } else {
        let both = vec![
            (Cyclic, &[29, 31][..]),
            (PaddedRader, &[167, 179]),
            (Packed, &[111, 123, 129, 141, 159, 177, 188]),
        ];
        let mut double = both.clone();
        double.push((Staged, &[58, 62, 87, 93]));
        [both, double]
    }
}

#[test]
fn routes_follow_the_pattern() {
    if !X86 && !ARM {
        return;
    }
    let single = <f32 as FftScalar>::Simd::LANES;
    for (name, routes, exceptions, lanes) in [
        ("f32", routes!(f32), &exceptions()[0], single),
        ("f64", routes!(f64), &exceptions()[1], single / 2),
    ] {
        for (i, &[forward, inverse]) in routes.iter().enumerate() {
            let n = i + 1;
            // `short_lengths` covers these.
            if n <= 7 {
                continue;
            }
            let exception = exceptions.iter().find(|(_, lengths)| lengths.contains(&n));
            let expected = exception.map_or(pattern(n, lanes), |&(route, _)| route);
            assert_eq!([forward, inverse], [expected; 2], "{name} length {n}");
            assert!(
                exception.is_none() || expected != pattern(n, lanes),
                "{name} length {n} is no longer an exception"
            );
        }
    }
}

#[test]
fn short_lengths() {
    if !X86 && !ARM {
        return;
    }
    for (routes, lanes) in [
        (routes!(f32), <f32 as FftScalar>::Simd::LANES),
        (routes!(f64), <f64 as FftScalar>::Simd::LANES),
    ] {
        let four = if lanes == 8 {
            Route::CooleyTukey
        } else {
            Route::DirectRow
        };
        for (n, route) in [
            (1, Route::Identity),
            (2, Route::CooleyTukey),
            (3, Route::Broadcast),
            (4, four),
            (5, Route::Broadcast),
            (6, Route::DirectRow),
            (7, Route::Broadcast),
        ] {
            assert_eq!(routes[n - 1], [route; 2], "length {n}");
        }
    }
}

#[test]
fn single_column_scope() {
    for n in 1..=MAX_LEN {
        assert!(!sse2_single(n, 4) && !sse2_single(n, 8));
        assert_eq!(sse2_single(n, 2), X86 && n > 64 && n != 128);
    }
}

#[test]
fn prime_tail_scope() {
    for lanes in [1, 2, 4, 8] {
        let x86 = cfg!(target_arch = "x86_64");
        assert_eq!(overlap_prime_tail(lanes), x86 && lanes == 4);
    }
}

#[test]
fn prime_scope() {
    for n in 1..=MAX_LEN {
        assert!(!prefer_cyclic(n, 1) && !prefer_rader(n, 1) && !prefer_padded_rader(n, 1));
        for lanes in [2, 4, 8] {
            let (cyclic, rader) = (prefer_cyclic(n, lanes), prefer_rader(n, lanes));
            assert!(!(cyclic && rader));
            assert_eq!(cyclic || rader, supports_cyclic(n), "{n}");
            let padded = X86 && !FMA && matches!(n, 167 | 179);
            assert_eq!(prefer_padded_rader(n, lanes), padded);
        }
    }
    // N - 1 is twice a prime, which has no fast transform.
    for n in [83, 107, 167, 179] {
        assert!(prefer_cyclic(n, 8));
    }
    for n in [61, 67, 149, 173, 199] {
        assert!(prefer_rader(n, 8));
    }
}

#[test]
fn staged_scope() {
    for n in 1..=MAX_LEN {
        for (lanes, scalar) in [(4, 4), (2, 8), (8, 4), (4, 8)] {
            if is_prime(n) || factorize(n).len < 2 {
                assert!(!prefer_staged(n, lanes, scalar));
            }
        }
    }
    let x86 = cfg!(target_arch = "x86_64");
    let arm = cfg!(target_arch = "aarch64");
    assert!(prefer_staged(201, 1, 4));
    assert!(!prefer_staged(128, 4, 8));
    for n in [74, 148, 185] {
        assert_eq!(prefer_staged(n, 2, 8), x86 || arm);
        assert_eq!(prefer_staged(n, 8, 4), x86 || arm);
    }
    for (lanes, scalar) in [(2, 8), (4, 4)] {
        for n in [94, 158, 172, 183] {
            assert_eq!(prefer_staged(n, lanes, scalar), x86 || arm);
        }
        // SSE2 packs these.
        for n in [111, 177, 188] {
            assert_eq!(prefer_staged(n, lanes, scalar), arm);
        }
    }
    for n in [58, 62, 87, 93] {
        assert_eq!(prefer_staged(n, 2, 8), x86);
        assert!(!prefer_staged(n, 4, 4));
    }
    assert_eq!(prefer_staged(145, 4, 4), arm);
    assert!(!prefer_staged(145, 2, 8));
}

#[cfg(test)]
mod rader_planner_tests {
    use super::supports_rader;

    #[test]
    fn selects_smooth_prime_lengths_only() {
        for n in [
            17, 19, 23, 29, 31, 37, 41, 43, 61, 67, 71, 73, 89, 97, 101, 109, 113, 127, 151, 163,
            181, 193, 197, 199,
        ] {
            assert!(supports_rader(n), "size {n}");
        }
        for n in [1, 16, 21, 103, 107, 157] {
            assert!(!supports_rader(n), "size {n}");
        }
    }
}

#[test]
fn odd_kernel_boundary() {
    const {
        assert!(OddButterfly::<9>::SUPPORTED);
        assert!(OddButterfly::<15>::SUPPORTED);
        assert!(!OddButterfly::<17>::SUPPORTED);
    }
}
