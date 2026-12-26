//! Chooses the radix of every pass.
use super::radix::{has_rader, has_radix};
use crate::Complex;
use crate::factors::{factorize, is_prime};

pub(super) const MAX_PASSES: usize = 16;

// Nested large primes. Five levels cover every length up to 20,000.
pub(super) const LEVELS: usize = 5;

const ARM: bool = cfg!(target_arch = "aarch64");

#[derive(Copy, Clone)]
pub struct Plan {
    pub radices: [usize; MAX_PASSES],
    pub passes: usize,
    pub first: FirstPass,
    pub cost: usize,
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
    /// The same for a prime above `MAX_LEN`, with Rader's algorithm.
    Large,
}

const fn has_solo(r: usize) -> bool {
    r >= 29 && r <= crate::MAX_LEN && is_prime(r)
}

// The costs below are work per point, fitted to timings.
const fn solo_cost(r: usize) -> usize {
    560 + 12 * r
}

const fn interleaved(lanes: usize, bytes: usize) -> bool {
    cfg!(all(target_arch = "x86_64", target_feature = "avx")) && lanes * bytes == 32
}

// Arithmetic, a twiddle, a load and a store, plus a charge for values that do not
// fit in registers.
const fn cost(r: usize, lanes: usize, bytes: usize) -> usize {
    let registers = if ARM { 32 } else { 16 };
    let reloads = if !interleaved(lanes, bytes) {
        let composite = r.is_multiple_of(2) || ARM && !is_prime(r);
        let long = if lanes > 1 && r >= 16 && composite {
            60
        } else {
            0
        };
        40 * (2 * r + 2).saturating_sub(registers) / r + long
    } else if r + 2 <= registers {
        0
    } else if r.is_multiple_of(2) || has_rader(r) && !is_prime(r / 2) {
        32
    } else {
        280 * (r + 2 - registers) / r
    };
    let short = if lanes > 1 && r == 2 { 10 } else { 0 };
    20 * factorize(r).radix_sum() + 60 + reloads + short
}

// Decides between orders of the same radices.
const fn first_cost(r: usize, lanes: usize, bytes: usize) -> usize {
    if interleaved(lanes, bytes) {
        if r == 16 { 10 } else { 0 }
    } else if lanes * bytes == 32 && (r == 4 || has_solo(r)) {
        5
    } else {
        0
    }
}

// Starting the loop over the columns.
const fn loop_cost(columns: usize, lanes: usize, bytes: usize) -> usize {
    if interleaved(lanes, bytes) {
        30 / columns
    } else {
        0
    }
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
        return work * 3 / 2;
    }
    work
}

/// The cheapest radices for n, or None if a factor has no kernel. A shortest path
/// over the divisors of n, for samples of `bytes`.
pub const fn plan(n: usize, lanes: usize, bytes: usize) -> Option<Plan> {
    nested_plan(n, lanes, bytes, LEVELS)
}

const fn nested_plan(n: usize, lanes: usize, bytes: usize, levels: usize) -> Option<Plan> {
    // More than any length below a million has.
    const MAX_DIVISORS: usize = 256;
    let mut lengths = [0; MAX_DIVISORS];
    let mut costs = [usize::MAX; MAX_DIVISORS];
    let mut radices = [0; MAX_DIVISORS];
    let mut firsts = [FirstPass::Lanes; MAX_DIVISORS];
    let mut count = 0;
    let mut len = 2;
    while len <= n {
        if n.is_multiple_of(len) {
            lengths[count] = len;
            // The first pass needs a full vector of columns.
            if len * lanes <= n && has_radix(len) {
                // Partial groups repeat columns.
                let columns = n / len;
                costs[count] = cost(len, lanes, bytes) * columns.next_multiple_of(lanes) / columns
                    + 30 * (len.next_multiple_of(lanes) - len) / len
                    + loop_cost(columns, lanes, bytes)
                    + first_cost(len, lanes, bytes);
                radices[count] = len;
            }
            let solo = solo_cost(len) + first_cost(len, lanes, bytes);
            if has_solo(len) && solo < costs[count] {
                costs[count] = solo;
                radices[count] = len;
                firsts[count] = FirstPass::Solo;
            }
            if len > crate::MAX_LEN
                && levels > 0
                && is_prime(len)
                && let Some(inner) = nested_plan(len - 1, lanes, bytes, levels - 1)
            {
                // Two inner transforms, a product and three permutations.
                costs[count] = 2 * inner.cost + 700;
                radices[count] = len;
                firsts[count] = FirstPass::Large;
            }
            let mut i = 0;
            while i < count {
                let r = len / lengths[i];
                if len.is_multiple_of(lengths[i]) && costs[i] < usize::MAX && has_radix(r) {
                    let total = costs[i] + pass_cost(r, lengths[i], lanes, bytes);
                    if total < costs[count] {
                        costs[count] = total;
                        radices[count] = r;
                    }
                }
                i += 1;
            }
            count += 1;
        }
        len += 1;
    }
    if count == 0 || costs[count - 1] == usize::MAX {
        return None;
    }
    // Walk back from n, then reverse.
    let mut plan = Plan {
        cost: costs[count - 1],
        ..NO_PASSES
    };
    let mut i = count;
    let mut len = n;
    while i > 0 {
        i -= 1;
        if lengths[i] == len {
            plan.radices[plan.passes] = radices[i];
            plan.passes += 1;
            plan.first = firsts[i];
            len /= radices[i];
        }
    }
    let mut i = 0;
    while i < plan.passes / 2 {
        plan.radices.swap(i, plan.passes - 1 - i);
        i += 1;
    }
    Some(plan)
}

pub(super) const fn chosen<T>(n: usize, lanes: usize) -> Plan {
    if n < 2 {
        // Unused levels of nesting.
        return NO_PASSES;
    }
    plan(n, lanes, size_of::<Complex<T>>()).expect("no radix kernels for this length")
}

// Length of the transforms that pass s joins.
pub(super) const fn length_before<T>(n: usize, lanes: usize, s: usize) -> usize {
    let plan = chosen::<T>(n, lanes);
    let (mut len, mut i) = (1, 0);
    while i < s {
        len *= plan.radices[i];
        i += 1;
    }
    len
}

#[test]
#[cfg_attr(miri, ignore)]
fn every_length_to_20000_has_a_plan() {
    let step = if cfg!(debug_assertions) { 97 } else { 1 };
    for n in (crate::MAX_LEN + 1..=20_000)
        .step_by(step)
        .chain([2879, 9839])
    {
        for (lanes, bytes) in [(1, 16), (2, 16), (4, 16), (1, 8), (4, 8), (8, 8)] {
            assert!(plan(n, lanes, bytes).is_some(), "{n} with {lanes} lanes");
        }
    }
}
