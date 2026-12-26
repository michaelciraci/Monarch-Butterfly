use super::*;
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

fn largest_factor(n: usize) -> usize {
    let plan = factorize(n);
    plan.factors[plan.len - 1]
}

/// The pattern described at the top of `planner.rs`.
fn pattern(n: usize) -> Route {
    let p = largest_factor(n);
    if n != p {
        return if p >= 37 {
            Route::Staged
        } else {
            Route::TwoPass
        };
    }
    // FMA speeds up the direct sums more than Rader.
    let (first, smooth) = if FMA { (181, 13) } else { (61, 31) };
    if n < 37 {
        Route::SplitPrime
    } else if n >= first && largest_factor(n - 1) <= smooth {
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
            vec![(Cyclic, &[67]), (Staged, &[145, 155, 174, 186])],
            vec![(Cyclic, &[67]), (Rader, &[149, 173])],
        ]
    } else if FMA {
        [
            vec![(Cyclic, &[31, 199]), (Staged, &[128])],
            vec![(Cyclic, &[31]), (Staged, &[128]), (Rader, &[151, 163])],
        ]
    } else if AVX {
        [
            vec![
                (Cyclic, &[29, 31, 61, 67, 71, 79, 103, 131, 139, 191]),
                (PaddedRader, &[167, 173, 179]),
            ],
            vec![
                (Cyclic, &[29, 31, 61, 67, 71, 79, 89, 103, 139]),
                (PaddedRader, &[167, 179]),
                (Rader, &[149, 173]),
            ],
        ]
    } else {
        let both = vec![
            (Cyclic, &[29, 31, 67][..]),
            (PaddedRader, &[167, 173, 179]),
            (Packed, &[111, 123, 129, 141, 159, 177, 188]),
        ];
        let mut double = both.clone();
        double.extend([(Rader, &[149][..]), (Staged, &[58, 62, 87, 93])]);
        [both, double]
    }
}

#[test]
fn routes_follow_the_pattern() {
    if !X86 && !ARM {
        return;
    }
    for (name, routes, exceptions) in [
        ("f32", routes!(f32), &exceptions()[0]),
        ("f64", routes!(f64), &exceptions()[1]),
    ] {
        for (i, &[forward, inverse]) in routes.iter().enumerate() {
            let n = i + 1;
            // `small_butterfly_scope` covers these.
            if matches!(n, 1..=7 | 9 | 11 | 13) {
                continue;
            }
            let exception = exceptions.iter().find(|(_, lengths)| lengths.contains(&n));
            let expected = exception.map_or(pattern(n), |&(route, _)| route);
            assert_eq!([forward, inverse], [expected; 2], "{name} length {n}");
            assert!(
                exception.is_none() || expected != pattern(n),
                "{name} length {n} is no longer an exception"
            );
        }
    }
}

#[test]
fn small_butterfly_scope() {
    let linux = cfg!(target_os = "linux");
    let macos = cfg!(target_os = "macos");
    if !X86 && !(ARM && (linux || macos)) {
        return;
    }
    // Lengths of the direct rows forward and inverse, then of the swapped
    // inverse. The other odd lengths use `SmallOdd`.
    type Lengths = &'static [usize];
    let (single, double): ([Lengths; 3], [Lengths; 3]) = if ARM && macos {
        ([&[6], &[6], &[3, 5, 7, 9]], [&[5, 6, 7], &[5, 6, 7], &[9]])
    } else if ARM {
        ([&[6], &[6], &[3, 5, 7, 9]], [&[6, 7], &[5, 6, 7], &[9]])
    } else if FMA {
        (
            [&[5, 6], &[5, 6], &[9, 11, 13]],
            [&[6], &[5, 6, 7], &[3, 9, 11]],
        )
    } else {
        let rows: Lengths = &[3, 5, 6, 7, 9];
        ([rows, rows, &[11, 13]], [rows, rows, &[11]])
    };
    for (name, routes, [forward, inverse, swapped]) in
        [("f32", routes!(f32), single), ("f64", routes!(f64), double)]
    {
        for n in [1, 2, 3, 4, 5, 6, 7, 9, 11, 13] {
            let expected = |rows: Lengths, swapped: Lengths| match n {
                1 => Route::Identity,
                2 | 4 => Route::CooleyTukey,
                _ if rows.contains(&n) => Route::DirectRow,
                _ if swapped.contains(&n) => Route::SwappedOdd,
                _ => Route::SmallOdd,
            };
            let expected = [expected(forward, &[]), expected(inverse, swapped)];
            assert_eq!(routes[n - 1], expected, "{name} length {n}");
        }
    }
}

#[test]
fn standalone_schedule_scope() {
    for n in 1..=MAX_LEN {
        assert!(!sse2_short(n, 2));
        assert_eq!(avx_height(n, 8).is_some(), matches!(n, 36 | 48 | 72));
        assert_eq!(avx_height(n, 4).is_some(), matches!(n, 12 | 48 | 72));
    }
    assert_eq!((1..=MAX_LEN).filter(|&n| sse2_short(n, 4)).count(), 17);
    assert!(!sse2_short(72, 4));
    assert_eq!(avx_height(72, 8), Some(4));
    assert_eq!(avx_height(72, 4), Some(12));
}

#[test]
fn rader_outline_scope() {
    let all = cfg!(target_arch = "aarch64");
    let avx = cfg!(all(target_arch = "x86_64", target_feature = "avx"));
    assert_eq!(outline_rader_inner::<f32>(88), all || avx);
    let sse2 = cfg!(target_arch = "x86_64") && !avx;
    assert_eq!(outline_rader_inner::<f64>(88), all || sse2);
    for inner in 1..crate::MAX_LEN {
        assert_eq!(
            sse2_rader_columns(inner, 2),
            cfg!(target_arch = "x86_64") && matches!(inner + 1, 61 | 71 | 73 | 79 | 89 | 97)
        );
        assert!(!sse2_rader_columns(inner, 4));
    }
    assert_eq!(outline_rader_inner::<f32>(112), all || avx);
    assert_eq!(outline_rader_inner::<f64>(112), all);
    assert_eq!(outline_rader_inner::<f32>(162), all);
    assert_eq!(outline_rader_inner::<f64>(162), all || avx);
    assert_eq!(outline_rader_inner::<f32>(192), all || avx);
    assert_eq!(outline_rader_inner::<f64>(192), all || avx);
    assert_eq!(outline_rader_inner::<f32>(190), all);
    assert_eq!(outline_rader_inner::<f64>(190), all);
}

#[test]
fn precomputed_rader_scope() {
    for lanes in [1, 2, 4, 8] {
        let avx = cfg!(target_arch = "x86_64") && lanes == 8;
        assert_eq!(precompute_rader_f32(lanes), avx);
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
fn cyclic_scope() {
    for n in 1..=MAX_LEN {
        for lanes in [1, 2, 4, 8] {
            for (cyclic, rader) in [
                (
                    prefer_cyclic::<f32>(n, lanes),
                    prefer_interleaved_rader::<f32>(n, lanes),
                ),
                (
                    prefer_cyclic::<f64>(n, lanes),
                    prefer_interleaved_rader::<f64>(n, lanes),
                ),
            ] {
                if lanes == 1 || !supports_cyclic(n) {
                    assert!(!cyclic);
                } else {
                    assert!(cyclic || rader, "{n} with {lanes} lanes");
                }
            }
        }
    }
    // No fast transform of length N - 1, or a cheap one.
    for n in [83, 107, 167, 179] {
        assert!(prefer_cyclic::<f32>(n, 8) && prefer_cyclic::<f64>(n, 2));
    }
    assert!(!prefer_cyclic::<f32>(193, 8) && !prefer_cyclic::<f64>(193, 4));
    #[cfg(target_arch = "x86_64")]
    for n in 1..=MAX_LEN {
        let padded = !crate::simd::USE_FMA && matches!(n, 167 | 173 | 179);
        assert_eq!(prefer_padded_rader::<f32>(n, 4), padded);
        assert_eq!(prefer_padded_rader::<f32>(n, 8), padded);
        // Packed Rader handles 173.
        assert_eq!(prefer_padded_rader::<f64>(n, 4), padded && n != 173);
        assert_eq!(prefer_padded_rader::<f64>(n, 2), padded);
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
    assert_eq!(prefer_staged(128, 4, 8), x86 && crate::simd::USE_FMA);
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
    fn interleaved_rader_scope() {
        for n in 1..=super::MAX_LEN {
            let slot = super::RADER_PLANS.slot[n];
            let packed = cfg!(any(target_arch = "x86_64", target_arch = "aarch64"))
                && matches!(n, 149 | 173);
            let eligible =
                packed || (n >= 17 && super::is_prime(n) && super::two_pass::supports(n - 1));
            assert_eq!(slot != usize::MAX, eligible);
            if eligible {
                assert_eq!(super::RADER_PLANS.inner[slot] + 1, n);
            }
            for lanes in [1, 2, 4, 8] {
                let single = super::prefer_interleaved_rader::<f32>(n, lanes);
                let double = super::prefer_interleaved_rader::<f64>(n, lanes);
                if lanes == 1 || !eligible {
                    assert!(!single && !double);
                } else if packed {
                    assert!(!single && double);
                } else {
                    assert_eq!(single, double);
                }
            }
        }
        for n in [61, 73, 109, 137, 181, 199] {
            assert!(super::prefer_interleaved_rader::<f32>(n, 4));
        }
        assert!(!super::prefer_interleaved_rader::<f64>(17, 4));
    }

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
