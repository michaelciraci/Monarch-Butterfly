//! Chooses the radix of every pass.
use super::cost::{CostModel, has_solo};
use super::radix::has_radix;
use crate::Complex;
use crate::factors::is_prime;

pub(super) const MAX_PASSES: usize = 16;

// Nested large primes. Five levels cover every length up to 20,000.
pub(super) const LEVELS: usize = 5;

#[derive(Copy, Clone)]
pub struct Plan {
    pub radices: [usize; MAX_PASSES],
    pub passes: usize,
    pub first: FirstPass,
    cost: usize,
}

#[derive(Copy, Clone, PartialEq, Eq)]
pub enum FirstPass {
    /// One column per SIMD lane.
    Lanes,
    /// One column at a time, with the kernel of a prime length.
    Solo,
    /// The same for a prime above `MAX_TUNED_LEN`, with Rader's algorithm.
    Large,
}

impl Plan {
    const NO_PASSES: Self = Self {
        radices: [1; MAX_PASSES],
        passes: 0,
        first: FirstPass::Lanes,
        cost: 0,
    };

    /// The cheapest radices for n, or None if a factor has no kernel. Samples have `bytes`.
    pub const fn try_new(n: usize, lanes: usize, bytes: usize) -> Option<Self> {
        Self::nested(n, CostModel { lanes, bytes }, LEVELS)
    }

    pub(super) const fn new<T>(n: usize, lanes: usize) -> Self {
        if n < 2 {
            // Unused levels of nesting.
            Self::NO_PASSES
        } else {
            Self::try_new(n, lanes, size_of::<Complex<T>>())
                .expect("no radix kernels for this length")
        }
    }

    /// A shortest path over the divisors of n: each is either a first pass, or a smaller
    /// divisor and one more pass. `levels` limits how deep large primes nest.
    const fn nested(n: usize, model: CostModel, levels: usize) -> Option<Self> {
        // More than any length below a million has.
        const MAX_DIVISORS: usize = 256;
        let mut found = [Best {
            len: 0,
            cost: usize::MAX,
            radix: 0,
            first: FirstPass::Lanes,
        }; MAX_DIVISORS];
        let mut count = 0;
        let mut len = 2;
        while len <= n {
            // For a fixed quotient q = n / len, only the last candidate n / q
            // can divide n. Skipping to it leaves at most 2 * sqrt(n) candidates.
            len = n / (n / len);
            if n.is_multiple_of(len) {
                let mut best = Best::first(n, len, model, levels);
                let mut i = 0;
                while i < count {
                    let before = found[i];
                    let radix = len / before.len;
                    if len.is_multiple_of(before.len)
                        && before.cost < usize::MAX
                        && has_radix(radix)
                    {
                        let cost = before.cost + model.later_pass(radix, before.len);
                        if cost < best.cost {
                            best.cost = cost;
                            best.radix = radix;
                        }
                    }
                    i += 1;
                }
                found[count] = best;
                count += 1;
            }
            len += 1;
        }
        if count == 0 || found[count - 1].cost == usize::MAX {
            return None;
        }
        // Walk back from n, then reverse.
        let mut plan = Self {
            cost: found[count - 1].cost,
            ..Self::NO_PASSES
        };
        let mut i = count;
        let mut len = n;
        while i > 0 {
            i -= 1;
            let last = found[i];
            if last.len == len {
                plan.radices[plan.passes] = last.radix;
                plan.passes += 1;
                plan.first = last.first;
                len /= last.radix;
            }
        }
        plan.radices.split_at_mut(plan.passes).0.reverse();
        Some(plan)
    }

    pub(super) const fn columns(&self, n: usize) -> usize {
        n / self.radices[0]
    }

    /// Where the first pass writes the bins of a column: its digits in reverse order.
    pub(super) const fn output_block(&self, n: usize, column: usize) -> usize {
        let (mut rest, mut span, mut block) = (column, n, 0);
        let mut s = self.passes;
        while s > 1 {
            s -= 1;
            let radix = self.radices[s];
            span /= radix;
            block += rest % radix * span;
            rest /= radix;
        }
        block
    }

    /// Whether pass s can leave real and imaginary parts apart in memory. The last pass
    /// never does, since it writes the result.
    pub(super) const fn can_split_after(&self, s: usize, width: usize) -> bool {
        if s + 1 == self.passes {
            false
        } else if s == 0 {
            // Standalone kernels always finish interleaved.
            matches!(self.first, FirstPass::Lanes) && self.radices[0].is_multiple_of(width)
        } else {
            self.length_before(s).is_multiple_of(width)
        }
    }

    /// Length of the transforms joined by this pass.
    pub(super) const fn length_before(&self, pass: usize) -> usize {
        let (mut len, mut i) = (1, 0);
        while i < pass {
            len *= self.radices[i];
            i += 1;
        }
        len
    }
}

/// The cheapest known passes for `len` points, which end with `radix`.
#[derive(Copy, Clone)]
struct Best {
    len: usize,
    /// `usize::MAX` if nothing works yet.
    cost: usize,
    radix: usize,
    first: FirstPass,
}

impl Best {
    /// The cheapest single pass for `len` points, as the first pass of length n.
    const fn first(n: usize, len: usize, model: CostModel, levels: usize) -> Self {
        let mut best = Self {
            len,
            cost: usize::MAX,
            radix: len,
            first: FirstPass::Lanes,
        };
        // This needs a full vector of columns.
        if len * model.lanes <= n && has_radix(len) {
            best.cost = model.first_pass(n, len);
        }
        let solo = model.solo_pass(len);
        if has_solo(len) && solo < best.cost {
            best.cost = solo;
            best.first = FirstPass::Solo;
        }
        if len > crate::MAX_TUNED_LEN
            && levels > 0
            && is_prime(len)
            && let Some(inner) = Plan::nested(len - 1, model, levels - 1)
        {
            best.cost = model.large_pass(inner.cost);
            best.first = FirstPass::Large;
        }
        best
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_the_first_pass_can_handle_a_prime_above_200() {
        assert!(Plan::try_new(211 * 199, 4, 8).is_some());
        assert!(Plan::try_new(211 * 211, 4, 8).is_none());
    }

    #[test]
    #[cfg_attr(miri, ignore)]
    fn every_length_to_20000_has_a_plan() {
        let step = if cfg!(debug_assertions) { 97 } else { 1 };
        for n in (crate::MAX_TUNED_LEN + 1..=20_000)
            .step_by(step)
            .chain([2879, 9839])
        {
            for (lanes, bytes) in [(1, 16), (2, 16), (4, 16), (8, 16), (1, 8), (4, 8), (8, 8)] {
                assert!(
                    Plan::try_new(n, lanes, bytes).is_some(),
                    "{n} with {lanes} lanes"
                );
            }
        }
    }
}
