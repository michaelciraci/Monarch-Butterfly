//! Chooses the height of the matrix, which is the radix of the first pass.
use crate::butterflies::{has_butterfly, RADICES};
use crate::factors::factorize;
#[cfg(test)]
use crate::{FftScalar, SimdBackend};

// Use the new radix only to fill gaps. Replacing an existing pair can
// also change a Rader caller that uses the same length for convolution.
pub(super) const fn allow_pair(h: usize, w: usize) -> bool {
    if h == 25 || w == 25 {
        let n = h * w;
        let mut i = 0;
        while i < RADICES.len() {
            let other = RADICES[i];
            let width = n / other;
            if other != 25
                && width != 25
                && width >= 4
                && n.is_multiple_of(other)
                && has_butterfly(width)
            {
                return false;
            }
            i += 1;
        }
    }
    true
}

// Estimate work in units of row operations. Each factor contributes a
// stage, and a partial tile costs as much as a full tile. Break ties by
// keeping the smaller first pass, reducing the number of live input rows.
pub(super) const fn radix(n: usize) -> Option<usize> {
    select(n, 0, None)
}

pub(super) const fn scheduled_radix(n: usize, lanes: usize) -> Option<usize> {
    let original = radix(n);
    if cfg!(any(target_arch = "aarch64", target_arch = "x86_64")) {
        select(n, lanes, original)
    } else {
        original
    }
}

// These short first passes measured faster in standalone transforms.
// Rader's two inner calls have different register lifetimes. Keep their
// existing schedule, as well as the separate AVX short-first kernel.
pub(super) const fn plan_radix(n: usize, lanes: usize, rader_inner: bool) -> Option<usize> {
    if !rader_inner && cfg!(target_arch = "aarch64") {
        match (n, lanes) {
            (18, 2) | (42, 4) => return Some(2),
            (24 | 42, 2) => return Some(3),
            _ => {}
        }
    }
    if !rader_inner && cfg!(all(target_arch = "x86_64", not(target_feature = "avx"))) {
        match (n, lanes) {
            (24 | 42 | 48, 2 | 4) | (30 | 36, 4) => return Some(2),
            (36, 2) | (54, 4) => return Some(3),
            _ => {}
        }
    }
    scheduled_radix(n, lanes)
}

// A zero lane count selects the original four-column model used for
// determining support. A second search ranks eligible native tiles and
// keeps the original plan if none qualify.
const fn select(n: usize, lanes: usize, original: Option<usize>) -> Option<usize> {
    let mut best = original;
    let mut cost = usize::MAX;
    let mut i = 0;
    while i < RADICES.len() {
        let h = RADICES[i];
        i += 1;
        if !n.is_multiple_of(h) {
            continue;
        }
        let w = n / h;
        // The first tile always loads four contiguous samples.
        if w < 4 {
            continue;
        }
        if !has_butterfly(w) || !allow_pair(h, w) {
            continue;
        }
        let score = if lanes == 0 {
            w.div_ceil(4) * h * factorize(h).radix_sum()
                + h.div_ceil(4) * w * factorize(w).radix_sum()
        } else {
            // Paired x86 measurements favor two rows feeding radix 9
            // over both the interleaved and padded three-row plans.
            // SSE2 doubles benefit from the single-column radix-3 path.
            #[cfg(target_arch = "x86_64")]
            if lanes >= 4 && h == 2 && w == 9 {
                return Some(h);
            }
            // Keep the smaller butterfly first to limit live values
            // during the transpose.
            if h > w {
                continue;
            }
            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            {
                super::tiled::estimate(h, w, lanes, matches!(original, Some(r) if r == h))
            }
            #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
            {
                unreachable!()
            }
        };
        if score < cost {
            best = Some(h);
            cost = score;
        }
    }
    best
}

pub(super) const fn supports(n: usize) -> bool {
    radix(n).is_some()
}

#[test]
fn every_compatible_pair_has_a_plan() {
    for &h in RADICES {
        for &w in RADICES {
            let n = h * w;
            if w < 4 || n > crate::MAX_LEN {
                continue;
            }
            let selected = radix(n).unwrap();
            assert!(RADICES.contains(&selected) && RADICES.contains(&(n / selected)));
            assert!(n.is_multiple_of(selected) && n / selected >= 4);
        }
    }
}

#[test]
fn measured_plans_only_change_standalone_factors() {
    // (length, f32 height, f64 height), with zero keeping the tile estimate.
    let preferences: &[(usize, usize, usize)] = if cfg!(target_arch = "aarch64") {
        &[(18, 0, 2), (24, 0, 3), (42, 2, 3)]
    } else if cfg!(all(target_arch = "x86_64", not(target_feature = "avx"))) {
        &[
            (24, 2, 2),
            (30, 2, 0),
            (36, 2, 3),
            (42, 2, 2),
            (48, 2, 2),
            (54, 3, 0),
        ]
    } else {
        &[]
    };
    for n in 1..=crate::MAX_LEN {
        let (_, single, double) = preferences
            .iter()
            .copied()
            .find(|p| p.0 == n)
            .unwrap_or_default();
        for (lanes, height) in [
            (<f32 as FftScalar>::Simd::LANES, single),
            (<f64 as FftScalar>::Simd::LANES, double),
        ] {
            let original = scheduled_radix(n, lanes);
            assert_eq!(plan_radix(n, lanes, true), original);
            let expected = if height == 0 { original } else { Some(height) };
            assert_eq!(
                plan_radix(n, lanes, false),
                expected,
                "n={n}, lanes={lanes}"
            );
        }
    }
}

#[test]
fn scheduled_factors_preserve_support() {
    for n in 1..=crate::MAX_LEN {
        for lanes in [
            <f32 as FftScalar>::Simd::LANES,
            <f64 as FftScalar>::Simd::LANES,
        ] {
            let chosen = scheduled_radix(n, lanes);
            assert_eq!(chosen.is_some(), supports(n));
            if let Some(h) = chosen {
                assert!(n.is_multiple_of(h) && n / h >= 4);
                assert!(RADICES.contains(&h) && RADICES.contains(&(n / h)));
            }
        }
    }
}

#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
#[test]
fn native_factors_avoid_excess_overlap() {
    let lanes = <f32 as FftScalar>::Simd::LANES;
    assert_eq!(radix(54), Some(3));
    assert_eq!(scheduled_radix(54, lanes), Some(6));
    assert_eq!(scheduled_radix(30, lanes), radix(30));
    assert_eq!(
        scheduled_radix(30, <f64 as FftScalar>::Simd::LANES),
        radix(30)
    );
    assert_eq!(scheduled_radix(27, lanes), radix(27));
}

#[cfg(target_arch = "x86_64")]
#[test]
fn overlapping_tiles_respect_first_pass_pressure() {
    let single = <f32 as FftScalar>::Simd::LANES;
    let double = <f64 as FftScalar>::Simd::LANES;
    for n in [56, 72, 84] {
        assert_eq!(scheduled_radix(n, single), Some(4));
    }
    assert_eq!(scheduled_radix(96, single), Some(8));
    if double == 2 {
        assert_eq!(scheduled_radix(56, double), Some(7));
    } else {
        assert_eq!(scheduled_radix(56, double), Some(4));
        assert_eq!(scheduled_radix(84, double), Some(4));
    }
}

#[cfg(all(test, target_arch = "x86_64"))]
const _: () = {
    let single = <f32 as FftScalar>::Simd::LANES;
    let double = <f64 as FftScalar>::Simd::LANES;
    assert!(matches!(scheduled_radix(18, single), Some(2)));
    assert!(matches!(scheduled_radix(18, double), Some(h) if h == if double == 2 { 3 } else { 2 }));
    assert!(matches!(scheduled_radix(12, single), Some(3)));
    assert!(matches!(scheduled_radix(54, single), Some(6)));
};

#[test]
fn radix25_catalogue_scope() {
    for n in [50, 75, 100, 150, 200] {
        for lanes in [2, 4, 8] {
            let h = scheduled_radix(n, lanes).unwrap();
            assert!(h != 25 && n / h != 25);
        }
    }
    for n in [125, 175] {
        assert!(supports(n));
    }
}
