//! Chooses the height of the matrix, which is the radix of the first pass.
use crate::butterflies::{has_butterfly, RADICES};
use crate::factors::factorize;

// Use this radix only to fill gaps.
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

// Estimate work in units of operations on four columns. Each factor contributes a
// stage, and a partial tile costs as much as a full tile. Break ties by
// keeping the smaller first pass, reducing the number of live input rows.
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
        let score = w.div_ceil(4) * h * factorize(h).radix_sum()
            + h.div_ceil(4) * w * factorize(w).radix_sum();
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
fn radix25_only_fills_gaps() {
    for n in [50, 75, 100, 150, 200] {
        let h = radix(n).unwrap();
        assert!(h != 25 && n / h != 25);
    }
    for n in [125, 175] {
        assert!(radix(n).is_some());
    }
}
