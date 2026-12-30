//! Chooses the first of two radices.
use crate::butterflies::{RADICES, has_butterfly};

/// Whether to use registers of four samples instead of eight. The second pass
/// stores whole registers, and 4 x 4 was faster than 8 x 2 for length 16.
pub(super) const fn use_compact(n: usize, samples: usize) -> bool {
    samples == 8 && (n == 16 || height(n, samples).unwrap() < samples)
}

/// Rows of the matrix, for registers of `samples`.
pub(super) const fn height(n: usize, samples: usize) -> Option<usize> {
    // Fit all rows in one vector for the second pass. With four lanes and
    // 12 samples, we run three 4-point FFTs, then four 3-point FFTs.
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
    // Longer first, unless only the shorter one fills registers.
    let shorter = !h.is_multiple_of(samples)
        && (c.is_multiple_of(samples) || c >= samples && crate::tuning::long_second(h));
    Some(if shorter { c } else { h })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_two_pass_length_has_a_shape() {
        for n in 1..=crate::MAX_TUNED_LEN {
            for samples in [1, 2, 4, 8] {
                let Some(h) = height(n, samples) else {
                    let paired = |&h: &usize| n.is_multiple_of(h) && has_butterfly(n / h);
                    assert!(!RADICES.iter().any(paired), "{n}");
                    continue;
                };
                assert!(n.is_multiple_of(h));
                assert!(has_butterfly(h));
                assert!(has_butterfly(n / h));
                // The kernel stores whole registers.
                assert!(h >= samples || n < 10 || use_compact(n, samples));
            }
        }
    }
}
