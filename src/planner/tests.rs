use super::*;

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
    assert_eq!(
        FftPlan::<88, false>::outline_rader_inner::<f32>(),
        all || avx
    );
    let sse2 = cfg!(target_arch = "x86_64") && !avx;
    assert_eq!(
        FftPlan::<88, true>::outline_rader_inner::<f64>(),
        all || sse2
    );
    for inner in 1..crate::MAX_LEN {
        assert_eq!(
            sse2_rader_columns(inner, 2),
            cfg!(target_arch = "x86_64") && matches!(inner + 1, 61 | 71 | 73 | 79 | 89 | 97)
        );
        assert!(!sse2_rader_columns(inner, 4));
    }
    assert_eq!(
        FftPlan::<112, true>::outline_rader_inner::<f32>(),
        all || avx
    );
    assert_eq!(FftPlan::<112, false>::outline_rader_inner::<f64>(), all);
    assert_eq!(FftPlan::<162, false>::outline_rader_inner::<f32>(), all);
    assert_eq!(
        FftPlan::<162, true>::outline_rader_inner::<f64>(),
        all || avx
    );
    assert_eq!(
        FftPlan::<192, false>::outline_rader_inner::<f32>(),
        all || avx
    );
    assert_eq!(
        FftPlan::<192, true>::outline_rader_inner::<f64>(),
        all || avx
    );
    assert_eq!(FftPlan::<190, false>::outline_rader_inner::<f32>(), all);
    assert_eq!(FftPlan::<190, true>::outline_rader_inner::<f64>(), all);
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
    // 47 - 1 and 59 - 1 have no fast transform.
    assert_eq!(prefer_staged(94, 2, 8), arm);
    assert_eq!(prefer_staged(118, 2, 8), arm);
    for n in [58, 62, 87, 93] {
        assert_eq!(prefer_staged(n, 2, 8), x86);
        assert!(!prefer_staged(n, 4, 4));
    }
    assert_eq!(prefer_staged(145, 4, 4), arm);
    assert!(!prefer_staged(145, 2, 8));
}

#[cfg(test)]
mod rader_planner_tests {
    use super::{supports_rader, Algorithm, FftPlan};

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
        macro_rules! check_large_prime {
            ($n:literal) => {
                assert!(
                    matches!(FftPlan::<$n, false>::algorithm::<f64>(), Algorithm::Rader),
                    "f64 size {}",
                    $n
                );
                assert!(
                    !matches!(FftPlan::<$n, true>::algorithm::<f32>(), Algorithm::Rader),
                    "f32 size {}",
                    $n
                );
            };
        }
        check_large_prime!(163);
        check_large_prime!(181);
        check_large_prime!(193);
        check_large_prime!(197);
        check_large_prime!(199);

        assert!(!matches!(
            FftPlan::<109, false>::algorithm::<f64>(),
            Algorithm::Rader
        ));
        assert!(matches!(
            FftPlan::<103, false>::algorithm::<f32>(),
            Algorithm::OddButterfly
        ));
    }
}

#[cfg(test)]
mod planner_tests {
    #[test]
    fn odd_kernel_boundary() {
        use super::{Algorithm, FftPlan, OddButterfly};
        assert!(matches!(
            FftPlan::<9, false>::ALGORITHM,
            Algorithm::OddButterfly
        ));
        const {
            assert!(OddButterfly::<9>::SUPPORTED);
            assert!(OddButterfly::<15>::SUPPORTED);
            assert!(!OddButterfly::<17>::SUPPORTED);
        }
    }

    #[test]
    fn standalone_inverse_scope() {
        use super::FftPlan;
        let x86 = cfg!(target_arch = "x86_64");
        let arm = cfg!(all(
            target_arch = "aarch64",
            any(target_os = "macos", target_os = "linux")
        ));
        fn check<const N: usize>(single: bool, double: bool) {
            assert!(!FftPlan::<N, false>::swap_inverse_pairs::<f32>());
            assert!(!FftPlan::<N, false>::swap_inverse_pairs::<f64>());
            assert_eq!(FftPlan::<N, true>::swap_inverse_pairs::<f32>(), single);
            assert_eq!(FftPlan::<N, true>::swap_inverse_pairs::<f64>(), double);
        }
        check::<3>(arm, x86);
        check::<5>(arm, false);
        check::<7>(arm, false);
        check::<9>(arm || x86, arm || x86);
        check::<11>(x86, x86);
        check::<13>(x86, false);
        check::<17>(false, false);
    }

    #[test]
    fn standalone_row_scope() {
        use super::FftPlan;
        let linux_arm = cfg!(all(target_arch = "aarch64", target_os = "linux"));
        let apple = cfg!(all(target_arch = "aarch64", target_os = "macos"));
        let inverse = cfg!(target_arch = "x86_64") || linux_arm || apple;
        assert_eq!(
            FftPlan::<5, false>::direct_row::<f32>(),
            cfg!(target_arch = "x86_64")
        );
        assert_eq!(FftPlan::<5, true>::direct_row::<f64>(), inverse);
        let unfused_x86 = cfg!(all(target_arch = "x86_64", not(target_feature = "fma")));
        assert_eq!(
            FftPlan::<5, false>::direct_row::<f64>(),
            apple || unfused_x86
        );
        assert_eq!(FftPlan::<7, true>::direct_row::<f64>(), inverse);
        assert_eq!(
            FftPlan::<7, false>::direct_row::<f64>(),
            linux_arm || apple || unfused_x86
        );
        assert!(FftPlan::<6, true>::direct_row::<f32>());
        assert!(FftPlan::<6, false>::direct_row::<f64>());
        assert_eq!(FftPlan::<7, false>::direct_row::<f32>(), unfused_x86);
        fn check<const N: usize>(expected: bool) {
            assert_eq!(FftPlan::<N, false>::direct_row::<f32>(), expected);
            assert_eq!(FftPlan::<N, true>::direct_row::<f32>(), expected);
            assert_eq!(FftPlan::<N, false>::direct_row::<f64>(), expected);
            assert_eq!(FftPlan::<N, true>::direct_row::<f64>(), expected);
        }
        check::<3>(unfused_x86);
        check::<9>(unfused_x86);
        check::<11>(false);
        check::<13>(false);
    }
}
