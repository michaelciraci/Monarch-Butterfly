//! Chooses the radix of every pass from the length alone.
use super::radix::{has_rader, has_radix};
use crate::factors::{factorize, is_prime};
use crate::Complex;

pub(super) const MAX_PASSES: usize = 16;

// Large primes P can lead to other large primes through P - 1. Five levels
// cover every length up to 20000, and three every length up to 2878.
pub(super) const LEVELS: usize = 5;

const ARM: bool = cfg!(target_arch = "aarch64");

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
const fn has_solo(r: usize) -> bool {
    r >= 29 && r <= crate::MAX_LEN && is_prime(r)
}

// Work per point in the units of `cost`, fitted to the standalone primes.
const fn solo_cost(r: usize) -> usize {
    560 + 12 * r
}

/// Whether one register holds both parts of its samples. See `keeps_interleaved`.
const fn interleaved(lanes: usize, bytes: usize) -> bool {
    cfg!(all(target_arch = "x86_64", target_feature = "avx")) && lanes * bytes == 32
}

// Work per point: arithmetic, a twiddle, a load and a store, and reloads for
// values that do not fit in registers. Relative units, the same for every N.
// Split values take two registers each, and each one that does not fit adds to
// the work. Even radices from 16 up add a fixed charge, since 4 x 4 took less
// time than 16 on NEON, SSE2 and AVX. On ARM, 21 and 25 do too. Neither was
// timed without vectors, so those targets have no such charge.
// Interleaved values fit up to radix 14. Above that, a fixed charge matched the
// timings of even radices and Rader's algorithm, just enough for radix 16 to
// lose to two smaller passes. Other odd radices (21, 25) hold many constants
// too, and got slower with every value. So did 47, where Rader's algorithm needs
// a butterfly of length 23.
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
    // Otherwise 2 x 8 ties with 4 x 4.
    let short = if lanes > 1 && r == 2 { 10 } else { 0 };
    20 * factorize(r).radix_sum() + 60 + reloads + short
}

// Decides between orders of the same radices. A first pass of radix 4 has twice
// the transposes to start as one of radix 8, which shows with 16-byte registers.
// Radix 16 has its transposes on top of its reloads.
const fn first_cost(r: usize, lanes: usize, bytes: usize) -> usize {
    if interleaved(lanes, bytes) {
        if r == 16 {
            10
        } else {
            0
        }
    } else if lanes * bytes == 32 && (r == 4 || has_solo(r)) {
        5
    } else {
        0
    }
}

// Starting the loop over the columns, per point. Measured on AVX only.
const fn loop_cost(columns: usize, lanes: usize, bytes: usize) -> usize {
    if interleaved(lanes, bytes) {
        30 / columns
    } else {
        0
    }
}

// Work per point for a pass that joins transforms of length `len`.
const fn pass_cost(r: usize, len: usize, lanes: usize, bytes: usize) -> usize {
    // Fewer columns than lanes need padded copies, which stall. Only lengths
    // such as 7^3 have no other choice.
    if len < lanes {
        return 5 * cost(r, lanes, bytes);
    }
    // Rows that do not divide into vectors cannot stay split between passes.
    // Measured on ARM only.
    let joined = if ARM && !len.is_multiple_of(lanes) {
        40
    } else {
        0
    };
    // Whole vectors, including repeated lanes.
    let work = cost(r, lanes, bytes) * len.next_multiple_of(lanes) / len
        + loop_cost(len, lanes, bytes)
        + joined;
    // Rows this far apart share cache sets, usually 8 ways each. On ARM, L1
    // caches have larger ways, and some have only 4 of them.
    let (way, ways) = if ARM { (16384, 4) } else { (4096, 8) };
    if (len * bytes).is_multiple_of(way) && r > ways {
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

// Every scalar and vector width, since any of them can lack columns. Without
// unsafe code, this only costs Miri time.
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
