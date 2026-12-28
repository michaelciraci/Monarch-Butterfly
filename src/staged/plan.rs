//! Chooses the radix of every pass.
use super::radix::{has_rader, has_radix};
use crate::Complex;
use crate::factors::{is_prime, radix_sum};

pub(super) const MAX_PASSES: usize = 16;

// Nested large primes. Five levels cover every length up to 20,000.
pub(super) const LEVELS: usize = 5;

const AVX512: bool = cfg!(all(target_arch = "x86_64", target_feature = "avx512f"));
const VECTOR_BYTES: usize = if AVX512 { 64 } else { 32 };
const ARM: bool = cfg!(target_arch = "aarch64");

#[derive(Copy, Clone)]
pub struct Plan {
    pub radices: [usize; MAX_PASSES],
    pub passes: usize,
    pub first: FirstPass,
    cost: usize,
}

impl Plan {
    pub(super) const fn columns(&self, n: usize) -> usize {
        n / self.radices[0]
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

const NO_PASSES: Plan = Plan {
    radices: [1; MAX_PASSES],
    passes: 0,
    first: FirstPass::Lanes,
    cost: 0,
};

#[derive(Copy, Clone, PartialEq, Eq)]
pub enum FirstPass {
    /// One column per SIMD lane.
    Lanes,
    /// One column at a time, with the kernel of a prime length.
    Solo,
    /// The same for a prime above `MAX_TUNED_LEN`, with Rader's algorithm.
    Large,
}

/// The cheapest radices for n, or None if a factor has no kernel. Samples have `bytes`.
pub const fn try_plan(n: usize, lanes: usize, bytes: usize) -> Option<Plan> {
    nested_plan(n, lanes, bytes, LEVELS)
}

pub(super) const fn expect_plan<T>(n: usize, lanes: usize) -> Plan {
    if n < 2 {
        // Unused levels of nesting.
        NO_PASSES
    } else {
        try_plan(n, lanes, size_of::<Complex<T>>()).expect("no radix kernels for this length")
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

/// A shortest path over the divisors of n: each is either a first pass, or a smaller
/// divisor and one more pass. `levels` limits how deep large primes nest.
const fn nested_plan(n: usize, lanes: usize, bytes: usize, levels: usize) -> Option<Plan> {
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
            let mut best = best_first(n, len, lanes, bytes, levels);
            let mut i = 0;
            while i < count {
                let before = found[i];
                let radix = len / before.len;
                if len.is_multiple_of(before.len) && before.cost < usize::MAX && has_radix(radix) {
                    let cost = before.cost + pass_cost(radix, before.len, lanes, bytes);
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
    let mut plan = Plan {
        cost: found[count - 1].cost,
        ..NO_PASSES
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

/// The cheapest single pass for `len` points, as the first pass of length n.
const fn best_first(n: usize, len: usize, lanes: usize, bytes: usize, levels: usize) -> Best {
    let mut best = Best {
        len,
        cost: usize::MAX,
        radix: len,
        first: FirstPass::Lanes,
    };
    // This needs a full vector of columns.
    if len * lanes <= n && has_radix(len) {
        // Partial groups repeat columns.
        let columns = n / len;
        best.cost = cost(len, lanes, bytes) * columns.next_multiple_of(lanes) / columns
            + 30 * (len.next_multiple_of(lanes) - len) / len
            + loop_cost(columns, lanes, bytes)
            + first_cost(len, lanes, bytes);
    }
    let solo = solo_cost(len) + first_cost(len, lanes, bytes);
    if has_solo(len) && solo < best.cost {
        best.cost = solo;
        best.first = FirstPass::Solo;
    }
    if len > crate::MAX_TUNED_LEN
        && levels > 0
        && is_prime(len)
        && let Some(inner) = nested_plan(len - 1, lanes, bytes, levels - 1)
    {
        // Two inner transforms, a product and three permutations.
        best.cost = 2 * inner.cost + 700;
        best.first = FirstPass::Large;
    }
    best
}

const fn has_solo(r: usize) -> bool {
    r >= 29 && r <= crate::MAX_TUNED_LEN && is_prime(r)
}

// The costs below are work per point, fitted to timings.
const fn solo_cost(r: usize) -> usize {
    560 + 12 * r
}

// A pass that joins transforms of length `len`.
const fn pass_cost(r: usize, len: usize, lanes: usize, bytes: usize) -> usize {
    // Padded copies stall.
    if len < lanes {
        return 5 * cost(r, lanes, bytes);
    }
    // These cannot stay split between passes.
    let joined = if ARM && !len.is_multiple_of(lanes) {
        40
    } else {
        0
    };
    let work = cost(r, lanes, bytes) * len.next_multiple_of(lanes) / len
        + loop_cost(len, lanes, bytes)
        + joined;
    // Rows this far apart share cache sets.
    let (way, ways) = if ARM { (16384, 4) } else { (4096, 8) };
    if (len * bytes).is_multiple_of(way) && r > ways {
        work * 3 / 2
    } else {
        work
    }
}

// Arithmetic, a twiddle, a load and a store, plus a charge for values that do not
// fit in registers.
const fn cost(r: usize, lanes: usize, bytes: usize) -> usize {
    let registers = if ARM || AVX512 { 32 } else { 16 };
    let reloads = if !is_interleaved(lanes, bytes) {
        let composite = r.is_multiple_of(2) || ARM && !is_prime(r);
        let long = if lanes > 1 && r >= 16 && composite {
            60
        } else {
            0
        };
        40 * (2 * r + 2).saturating_sub(registers) / r + long
    } else if r + 2 <= registers {
        0
    } else if r.is_multiple_of(2) || has_rader(r) {
        32
    } else {
        280 * (r + 2 - registers) / r
    };
    let short = if lanes > 1 && r == 2 { 10 } else { 0 };
    20 * radix_sum(r) + 60 + reloads + short
}

// Decides between orders of the same radices.
const fn first_cost(r: usize, lanes: usize, bytes: usize) -> usize {
    if is_interleaved(lanes, bytes) {
        if r == 16 { 10 } else { 0 }
    } else if lanes * bytes == VECTOR_BYTES && (r == 4 || has_solo(r)) {
        5
    } else {
        0
    }
}

// Starting the loop over the columns.
const fn loop_cost(columns: usize, lanes: usize, bytes: usize) -> usize {
    if is_interleaved(lanes, bytes) {
        30 / columns
    } else {
        0
    }
}

const fn is_interleaved(lanes: usize, bytes: usize) -> bool {
    cfg!(all(target_arch = "x86_64", target_feature = "avx")) && lanes * bytes == VECTOR_BYTES
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_the_first_pass_can_handle_a_prime_above_200() {
        assert!(try_plan(211 * 199, 4, 8).is_some());
        assert!(try_plan(211 * 211, 4, 8).is_none());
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
                    try_plan(n, lanes, bytes).is_some(),
                    "{n} with {lanes} lanes"
                );
            }
        }
    }
}
