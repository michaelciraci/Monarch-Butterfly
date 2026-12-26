use super::*;
use crate::factors::largest_factor;
use crate::scalar::Arithmetic;
extern crate std;
use std::{vec, vec::Vec};

const X86: bool = cfg!(target_arch = "x86_64");
const ARM: bool = cfg!(target_arch = "aarch64");
const AVX: bool = cfg!(target_feature = "avx");
const FMA: bool = crate::simd::USE_FMA;

// The routes of lengths 1 to 200.
macro_rules! routes {
    ($t:ty) => {
        routes!(@tens $t, 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19)
    };
    (@tens $t:ty, $($tens:literal)*) => {
        [$(routes!(@ones $t, $tens, 1 2 3 4 5 6 7 8 9 10)),*].concat()
    };
    (@ones $t:ty, $tens:literal, $($ones:literal)*) => {
        [$(const { route::<{ 10 * $tens + $ones }, $t>() }),*]
    };
}

/// The pattern described at the top of `planner.rs`.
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
    } else {
        Route::Cyclic
    }
}

/// The measured exceptions to `pattern`, for f32 and f64.
fn exceptions() -> [Vec<(Route, &'static [usize])>; 2] {
    use Route::*;
    if ARM {
        [
            vec![(Staged, &[145, 155, 174, 186])],
            vec![(Staged, &[128])],
        ]
    } else if !X86 || FMA {
        [vec![], vec![]]
    } else if AVX {
        let both = vec![(PaddedRader, &[167, 179][..])];
        [both.clone(), both]
    } else {
        let both = vec![
            (PaddedRader, &[167, 179][..]),
            (Packed, &[111, 123, 129, 141, 159, 177, 188]),
        ];
        let mut double = both.clone();
        double.push((Staged, &[58, 62, 87, 93]));
        [both, double]
    }
}

#[test]
fn routes_follow_the_pattern() {
    for (name, routes, exceptions, lanes) in [
        (
            "f32",
            routes!(f32),
            &exceptions()[0],
            <f32 as Arithmetic>::Simd::LANES,
        ),
        (
            "f64",
            routes!(f64),
            &exceptions()[1],
            <f64 as Arithmetic>::Simd::LANES,
        ),
    ] {
        for (i, &route) in routes.iter().enumerate() {
            let n = i + 1;
            let exception = exceptions.iter().find(|(_, lengths)| lengths.contains(&n));
            let expected = exception.map_or(pattern(n, lanes), |&(route, _)| route);
            assert_eq!(route, expected, "{name} length {n}");
            assert!(
                exception.is_none() || expected != pattern(n, lanes),
                "{name} length {n} is no longer an exception"
            );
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
fn staged_scope() {
    for (lanes, scalar) in [(1, 4), (1, 8), (4, 4), (2, 8), (8, 4), (4, 8)] {
        for n in 1..=MAX_LEN {
            if factorize(n).len < 2 {
                assert!(!prefer_staged(n, lanes, scalar));
            }
        }
        assert!(prefer_staged(201, lanes, scalar));
    }
}
