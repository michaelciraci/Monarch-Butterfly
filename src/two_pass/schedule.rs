//! Chooses the first of two radices.
use crate::butterflies::{RADICES, has_butterfly};
use crate::factors::radix_sum;

/// Rows of the matrix, for registers of `samples`.
pub(super) const fn height(n: usize, samples: usize) -> Option<usize> {
    if samples == 1 {
        return radix(n);
    }
    // The second pass then runs only once.
    if n <= 80 && n.is_multiple_of(4) && has_butterfly(n / samples) {
        return Some(samples);
    }
    // Otherwise the closest pair, preferably of two that fill registers.
    let mut closest = None;
    let mut i = 0;
    while i < RADICES.len() {
        let h = RADICES[i];
        let c = n / h;
        if n.is_multiple_of(h) && h >= c && c >= 2 && has_butterfly(c) && allow_pair(h, c) {
            if h.is_multiple_of(samples) && c.is_multiple_of(samples) {
                return Some(h);
            }
            if closest.is_none() {
                closest = Some(h);
            }
        }
        i += 1;
    }
    let Some(h) = closest else { return None };
    let c = n / h;
    if h.is_multiple_of(samples) {
        return Some(h);
    }
    // Longer first, unless only the shorter one fills registers.
    let shorter = c.is_multiple_of(samples) || c >= samples && crate::tuning::long_second(h);
    Some(if shorter { c } else { h })
}

// Radix 25 only fills gaps.
const fn allow_pair(h: usize, w: usize) -> bool {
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

// The cheapest pair, counting partial tiles as full ones.
pub(super) const fn radix(n: usize) -> Option<usize> {
    let mut best = None;
    let mut cost = usize::MAX;
    let mut i = 0;
    while i < RADICES.len() {
        let h = RADICES[i];
        i += 1;
        let w = n / h;
        if !n.is_multiple_of(h) || w < 4 || !has_butterfly(w) || !allow_pair(h, w) {
            continue;
        }
        let score = w.div_ceil(4) * h * radix_sum(h) + h.div_ceil(4) * w * radix_sum(w);
        if score < cost {
            best = Some(h);
            cost = score;
        }
    }
    best
}

#[test]
fn every_compatible_pair_has_a_plan() {
    for &h in RADICES {
        for &w in RADICES {
            let n = h * w;
            if w < 4 || n > crate::MAX_TUNED_LEN {
                continue;
            }
            let selected = radix(n).unwrap();
            assert!(RADICES.contains(&selected) && RADICES.contains(&(n / selected)));
            assert!(n.is_multiple_of(selected) && n / selected >= 4);
        }
    }
}

#[test]
fn radix25_only_fills_gaps() {
    for n in [50, 75, 100, 150, 200] {
        let h = radix(n).unwrap();
        assert!(h != 25 && n / h != 25);
    }
    for n in [125, 175] {
        assert!(radix(n).is_some());
    }
}

#[test]
fn every_two_pass_length_has_a_shape() {
    for n in 1..=crate::MAX_TUNED_LEN {
        for samples in [1, 2, 4] {
            let Some(h) = height(n, samples) else {
                assert!(radix(n).is_none(), "{n}");
                continue;
            };
            assert!(n.is_multiple_of(h) && has_butterfly(h) && has_butterfly(n / h));
            // The kernel stores whole registers.
            assert!(h >= samples || n < 10);
        }
    }
}
