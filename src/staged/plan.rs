//! Chooses the radix of every pass from the length alone.
use super::lanes::keeps_interleaved;
use super::radix::has_radix;
use crate::factors::{factorize, is_prime};
use crate::Complex;

pub(super) const MAX_PASSES: usize = 16;

// Large primes P can lead to other large primes through P - 1. Three levels
// cover every length up to 1000 and nearly all up to 20000.
const LEVELS: usize = 3;

/// Radices of each pass, in the order they run.
#[derive(Copy, Clone)]
pub struct Plan {
    pub radices: [usize; MAX_PASSES],
    pub passes: usize,
    pub first: FirstPass,
    /// Estimated work per point, in the units of `cost`.
    pub cost: usize,
}

/// How the first pass handles its columns.
#[derive(Copy, Clone, PartialEq, Eq)]
pub enum FirstPass {
    /// One column per SIMD lane.
    Lanes,
    /// One column at a time, with the standalone kernel of a prime length.
    Solo,
    /// The same for a prime above `MAX_LEN`, with Rader's algorithm.
    Large,
}

/// Primes whose standalone kernels can run a first pass. One column fills
/// whole vectors by itself, so these need no minimum number of columns.
pub(super) const SOLO: [usize; 48] = {
    let mut primes = [1; 48];
    let (mut n, mut count) = (29, 0);
    while n <= crate::MAX_LEN {
        if is_prime(n) {
            primes[count] = n;
            count += 1;
        }
        n += 2;
    }
    primes
};

pub(super) const fn solo_slot(r: usize) -> Option<usize> {
    let mut slot = 0;
    while slot < SOLO.len() {
        if r > 1 && SOLO[slot] == r {
            return Some(slot);
        }
        slot += 1;
    }
    None
}

// Work per point in the units of `cost`, fitted to the standalone primes.
const fn solo_cost(r: usize) -> usize {
    560 + 12 * r
}

// Work per point: arithmetic, a twiddle, a load and a store, and reloads for
// values that do not fit in registers. Relative units, the same for every N.
// Split values take two registers each.
const fn cost(r: usize, bytes: usize) -> usize {
    let registers = if cfg!(target_arch = "aarch64") {
        32
    } else {
        16
    };
    let live = if keeps_interleaved(bytes) { r } else { 2 * r } + 2;
    20 * factorize(r).radix_sum() + 60 + 40 * live.saturating_sub(registers) / r
}

// Work per point for a pass that joins transforms of length `len`.
const fn pass_cost(r: usize, len: usize, lanes: usize, bytes: usize) -> usize {
    // Fewer columns than lanes need padded copies, which stall. Only lengths
    // such as 7^3 have no other choice.
    if len < lanes {
        return 5 * cost(r, bytes);
    }
    // Whole vectors, including repeated lanes.
    let work = cost(r, bytes) * len.next_multiple_of(lanes) / len;
    // Rows a multiple of 4 KiB apart share cache sets, usually 8 ways each.
    if (len * bytes).is_multiple_of(4096) && r > 8 {
        return work * 3 / 2;
    }
    work
}

/// The cheapest radices for n, or None without kernels for all its factors.
/// `bytes` is the size of a sample. A shortest path over the divisors of n,
/// where each pass multiplies the transform length by its radix.
pub const fn plan(n: usize, lanes: usize, bytes: usize) -> Option<Plan> {
    nested_plan(n, lanes, bytes, LEVELS)
}

// `levels` limits how often a large prime may lead to another one.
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
                costs[count] = cost(len, bytes) * columns.next_multiple_of(lanes) / columns
                    + 30 * (len.next_multiple_of(lanes) - len) / len;
                radices[count] = len;
            }
            if solo_slot(len).is_some() && solo_cost(len) < costs[count] {
                costs[count] = solo_cost(len);
                radices[count] = len;
                firsts[count] = FirstPass::Solo;
            }
            if len > crate::MAX_LEN && levels > 0 && is_prime(len) {
                if let Some(inner) = nested_plan(len - 1, lanes, bytes, levels - 1) {
                    // Two inner transforms, a product and three permutations.
                    costs[count] = 2 * inner.cost + 700;
                    radices[count] = len;
                    firsts[count] = FirstPass::Large;
                }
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
        radices: [1; MAX_PASSES],
        passes: 0,
        first: FirstPass::Lanes,
        cost: costs[count - 1],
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
        return Plan {
            radices: [1; MAX_PASSES],
            passes: 0,
            first: FirstPass::Lanes,
            cost: 0,
        };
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
