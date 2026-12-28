//! Chooses the first of two radices.
use crate::butterflies::{RADICES, has_butterfly};

/// The second pass stores whole registers. Also keep length 16 on the
/// 4 × 4 plan: the 8 × 2 plan fills only two lanes of each first-pass row
/// and took 1.55–2.74 times as long on the EPYC and Xeon runners.
pub(super) const fn use_compact(n: usize, samples: usize) -> bool {
    samples == 8 && (n == 16 || height(n, samples).unwrap() < samples)
}

/// Rows of the matrix, for registers of `samples`.
pub(super) const fn height(n: usize, samples: usize) -> Option<usize> {
    // The second pass then runs only once.
    if samples > 1
        && n <= 80
        && n.is_multiple_of(4)
        && n.is_multiple_of(samples)
        && has_butterfly(n / samples)
    {
        return Some(samples);
    }
    // Otherwise the closest pair, preferably of two that fill registers.
    let mut closest = None;
    let mut i = 0;
    while i < RADICES.len() {
        let h = RADICES[i];
        let c = n / h;
        if n.is_multiple_of(h) && h >= c && c >= 2 && has_butterfly(c) {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn short_avx512_shapes() {
        for (n, rows, columns, width) in [
            (16, 4, 4, 4),
            (20, 4, 5, 4),
            (32, 8, 4, 8),
            (48, 8, 6, 8),
            (80, 8, 10, 8),
        ] {
            let samples = if use_compact(n, 8) { 4 } else { 8 };
            assert_eq!(samples, width);
            assert_eq!(height(n, samples), Some(rows));
            assert_eq!(n, rows * columns);
            assert!(!use_compact(n, 4));
        }
    }

    #[test]
    fn every_two_pass_length_has_a_shape() {
        for n in 1..=crate::MAX_TUNED_LEN {
            for samples in [1, 2, 4, 8] {
                let Some(h) = height(n, samples) else {
                    let paired = |&h: &usize| n.is_multiple_of(h) && has_butterfly(n / h);
                    assert!(!RADICES.iter().any(paired), "{n}");
                    continue;
                };
                assert!(n.is_multiple_of(h) && has_butterfly(h) && has_butterfly(n / h));
                // The kernel stores whole registers.
                assert!(h >= samples || n < 10 || samples == 8 && height(n, 4).unwrap() >= 4);
            }
        }
    }
}
