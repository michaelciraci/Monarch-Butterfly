use super::*;
use crate::tuning::sse2_single;

const X86: bool = cfg!(target_arch = "x86_64");
const ARM: bool = cfg!(target_arch = "aarch64");
const AVX: bool = cfg!(target_feature = "avx");
const FMA: bool = crate::simd::X86_FMA;

/// The table at the top of `planner/mod.rs`.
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

/// Exceptions to `pattern`, based on timings.
fn exception(n: usize, double: bool) -> Option<Route> {
    match n {
        145 | 155 | 174 | 186 if ARM && !double => Some(Route::Staged),
        128 if ARM && double => Some(Route::Staged),
        167 | 179 if X86 && !FMA => Some(Route::PaddedRader),
        141 | 177 | 188 if X86 && !AVX => Some(Route::Packed),
        58 | 62 | 87 | 93 if X86 && !AVX && double => Some(Route::Staged),
        _ => None,
    }
}

#[test]
fn routes_follow_the_pattern() {
    fn check<T: FftScalar>() {
        let name = core::any::type_name::<T>();
        for n in 1..=MAX_LEN {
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
        assert_eq!(route::<T>(MAX_LEN + 1), Route::Staged);
    }
    check::<f32>();
    check::<f64>();
}

#[test]
fn single_column_scope() {
    for n in 1..=MAX_LEN {
        assert!(!sse2_single(n, 4) && !sse2_single(n, 8));
        assert_eq!(sse2_single(n, 2), X86 && n > 64 && n != 128);
    }
}
