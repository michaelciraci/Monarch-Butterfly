//! Choose the cheapest sequence of FFT passes at compile time.
use super::columns::CHUNK;
use super::cost::{CostModel, has_solo};
use super::padded::{MAX_PADDED_LEN, padded_len};
use super::radix::supports_single_pass;
use crate::Complex;
use crate::factors::{is_prime, largest_factor};

pub(super) const MAX_PASSES: usize = 16;

#[derive(Copy, Clone)]
pub struct Plan {
    radices: Radices,
    pub first: FirstPass,
    cost: usize,
}

#[derive(Copy, Clone)]
struct Radices {
    values: [usize; MAX_PASSES],
    len: usize,
}

impl Radices {
    const fn new() -> Self {
        Self {
            values: [1; MAX_PASSES],
            len: 0,
        }
    }

    const fn push(&mut self, radix: usize) {
        self.values[self.len] = radix;
        self.len += 1;
    }

    const fn reverse(&mut self) {
        self.values.split_at_mut(self.len).0.reverse();
    }

    const fn as_slice(&self) -> &[usize] {
        self.values.split_at(self.len).0
    }
}

/// How to transform the input columns. The first radix is the column height.
/// Examples use four lanes of `f32` complex samples on ARM64.
#[derive(Copy, Clone, PartialEq, Eq)]
pub enum FirstPass {
    /// Transform several columns together, one per SIMD lane.
    /// With 256 samples and radix 8, we process 32 columns in groups of four.
    Lanes,
    /// Run a standalone prime FFT on each column in turn.
    /// With 202 samples and radix 101, only two columns are available.
    Solo,
    /// Use Rader's algorithm for prime column heights above `MAX_TUNED_LEN`.
    /// For 422 samples, each of the two 211-point FFTs uses a 210-point convolution.
    Rader,
    /// Pad the convolution to a fast length when P - 1 is expensive or unsupported.
    /// For 2879 samples, 2878 = 2 * 1439 is slow, so the convolution takes 6144 points.
    PaddedRader,
}

impl Plan {
    /// Find the cheapest plan for this FFT.
    pub const fn try_new(fft_len: usize, lanes: usize, sample_bytes: usize) -> Option<Self> {
        Self::cheapest(
            fft_len,
            CostModel {
                lanes,
                bytes: sample_bytes,
            },
        )
    }

    pub(super) const fn new<T>(fft_len: usize, lanes: usize) -> Self {
        Self::try_new(fft_len, lanes, size_of::<Complex<T>>())
            .expect("no radix kernels for this length")
    }

    /// Block lengths must divide the FFT length. Try shorter blocks first
    /// so we can reuse their cheapest plans.
    const fn cheapest(fft_len: usize, model: CostModel) -> Option<Self> {
        let mut plans = PartialPlans::new();
        let mut previous = 1;
        while let Some(block_len) = next_divisor(fft_len, previous) {
            let first = PartialPlan::best_first_pass(fft_len, block_len, model);
            let best = plans.record_best(block_len, first, model);
            if block_len == fft_len {
                return plans.reconstruct(best);
            }
            previous = block_len;
        }
        None
    }

    pub(super) const fn first_radix(&self) -> usize {
        self.radix(0)
    }

    pub(super) const fn radix(&self, pass: usize) -> usize {
        self.radices.as_slice()[pass]
    }

    pub(super) const fn pass_count(&self) -> usize {
        self.radices.len
    }

    pub(super) const fn columns(&self, fft_len: usize) -> usize {
        fft_len / self.first_radix()
    }

    /// Reverse the column's radix digits so later passes join adjacent blocks.
    pub(super) const fn output_block(&self, fft_len: usize, column: usize) -> usize {
        let (mut remaining_digits, mut span, mut offset) = (column, fft_len, 0);
        let mut pass = self.pass_count();
        while pass > 1 {
            pass -= 1;
            let radix = self.radix(pass);
            span /= radix;
            offset += remaining_digits % radix * span;
            remaining_digits /= radix;
        }
        offset
    }

    /// Only intermediate passes may leave real and imaginary parts separate.
    pub(super) const fn can_split_after(&self, pass: usize, width: usize) -> bool {
        // One lane works in chunks.
        let width = if width == 1 { CHUNK } else { width };
        if pass + 1 == self.pass_count() {
            false
        } else if pass == 0 {
            // Standalone kernels always finish interleaved.
            matches!(self.first, FirstPass::Lanes) && self.first_radix().is_multiple_of(width)
        } else {
            self.length_before(pass).is_multiple_of(width)
        }
    }

    /// Length of the transforms joined by this pass.
    pub(super) const fn length_before(&self, pass: usize) -> usize {
        let (mut block_len, mut earlier_pass) = (1, 0);
        while earlier_pass < pass {
            block_len *= self.radix(earlier_pass);
            earlier_pass += 1;
        }
        block_len
    }
}

const fn next_divisor(fft_len: usize, previous: usize) -> Option<usize> {
    let mut candidate = previous + 1;
    while candidate <= fft_len {
        // Of all lengths with the same quotient, only the last can divide fft_len.
        let quotient = fft_len / candidate;
        candidate = fft_len / quotient;
        if fft_len.is_multiple_of(candidate) {
            return Some(candidate);
        }
        candidate += 1;
    }
    None
}

const MAX_DIVISORS: usize = 512;

/// One plan per reachable block length, in increasing order.
struct PartialPlans {
    entries: [Option<PartialPlan>; MAX_DIVISORS],
}

impl PartialPlans {
    const fn new() -> Self {
        Self {
            entries: [None; MAX_DIVISORS],
        }
    }

    /// Compare a single pass with every way to join shorter blocks.
    const fn record_best(
        &mut self,
        block_len: usize,
        mut best: Option<PartialPlan>,
        model: CostModel,
    ) -> Option<PartialPlan> {
        let mut index = 0;
        while index < self.entries.len() {
            let Some(input) = self.entries[index] else {
                self.entries[index] = best;
                return best;
            };
            if block_len.is_multiple_of(input.block_len) {
                let radix = block_len / input.block_len;
                if supports_single_pass(radix) {
                    let join = input.join(index, radix, model);
                    best = Some(join.choose_cheaper(best));
                }
            }
            index += 1;
        }
        None
    }

    /// Follow each join back to its input block.
    const fn reconstruct(&self, solution: Option<PartialPlan>) -> Option<Plan> {
        let Some(mut block) = solution else {
            return None;
        };
        let mut radices = Radices::new();
        let cost = block.cost;
        let first = loop {
            match block.pass {
                Pass::First(first) => {
                    radices.push(block.block_len);
                    break first;
                }
                Pass::Join { input_index } => {
                    let input = self.entries[input_index].expect("missing input block");
                    radices.push(block.block_len / input.block_len);
                    block = input;
                }
            }
        };
        radices.reverse();
        Some(Plan {
            radices,
            first,
            cost,
        })
    }
}

/// A candidate for one block length, with its total cost and final pass.
#[derive(Copy, Clone)]
struct PartialPlan {
    block_len: usize,
    cost: usize,
    pass: Pass,
}

#[derive(Copy, Clone)]
enum Pass {
    First(FirstPass),
    Join { input_index: usize },
}

impl PartialPlan {
    /// Keep the earlier choice on ties.
    const fn choose_cheaper(self, current: Option<Self>) -> Self {
        match current {
            Some(plan) if plan.cost <= self.cost => plan,
            _ => self,
        }
    }

    const fn first(radix: usize, strategy: FirstPass, cost: usize) -> Self {
        Self {
            block_len: radix,
            pass: Pass::First(strategy),
            cost,
        }
    }

    /// For 22 points this returns None. The planner can still join two 11-point blocks.
    const fn best_first_pass(fft_len: usize, radix: usize, model: CostModel) -> Option<Self> {
        use FirstPass::{Lanes, Solo};

        if radix > crate::MAX_TUNED_LEN {
            return Self::best_rader_pass(radix, model);
        }

        let mut best = None;
        let columns = fft_len / radix;
        // The first group must fill a vector. The last can repeat columns.
        if columns >= model.lanes && supports_single_pass(radix) {
            best = Some(Self::first(radix, Lanes, model.first_pass(fft_len, radix)));
        }
        if has_solo(radix) {
            let solo = Self::first(radix, Solo, model.solo_pass(radix));
            best = Some(solo.choose_cheaper(best));
        }
        best
    }

    const fn best_rader_pass(p: usize, model: CostModel) -> Option<Self> {
        if !is_prime(p) {
            return None;
        }
        // The in-place FFT cannot nest another large-prime convolution.
        let mut best = None;
        if largest_factor(p - 1) <= crate::MAX_TUNED_LEN {
            best = Self::rader(p, FirstPass::Rader, p - 1, model);
        }
        let len = padded_len(p);
        if len <= MAX_PADDED_LEN
            && let Some(padded) = Self::rader(p, FirstPass::PaddedRader, len, model)
        {
            best = Some(padded.choose_cheaper(best));
        }
        best
    }

    const fn rader(
        radix: usize,
        strategy: FirstPass,
        len: usize,
        model: CostModel,
    ) -> Option<Self> {
        let Some(inner) = Plan::cheapest(len, model) else {
            return None;
        };
        let cost = model.rader_pass(radix, len, inner.cost);
        Some(Self::first(radix, strategy, cost))
    }

    const fn join(self, input_index: usize, radix: usize, model: CostModel) -> Self {
        Self {
            block_len: self.block_len * radix,
            cost: self.cost + model.later_pass(radix, self.block_len),
            pass: Pass::Join { input_index },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn divisors_of_twelve_after_three() {
        assert_eq!(next_divisor(12, 3), Some(4));
        assert_eq!(next_divisor(12, 4), Some(6));
        assert_eq!(next_divisor(12, 6), Some(12));
        assert_eq!(next_divisor(12, 12), None);
    }

    #[test]
    fn fft_15_joins_five_blocks_of_three() {
        let plan = Plan::try_new(15, 4, 8).unwrap();
        assert_eq!(plan.radices.as_slice(), &[3, 5]);
        assert_eq!(plan.columns(15), 5);
        assert_eq!(plan.length_before(1), 3);
    }

    #[test]
    fn fft_15_has_too_few_columns_for_eight_lanes() {
        assert!(Plan::try_new(15, 8, 8).is_none());
    }

    #[test]
    fn fft_29_uses_a_single_prime_column() {
        let plan = Plan::try_new(29, 4, 8).unwrap();
        assert!(matches!(plan.first, FirstPass::Solo));
        assert_eq!(plan.radices.as_slice(), &[29]);
    }

    #[test]
    fn fft_422_joins_two_blocks_of_211() {
        let plan = Plan::try_new(422, 4, 8).unwrap();
        assert!(matches!(plan.first, FirstPass::Rader));
        assert_eq!(plan.radices.as_slice(), &[211, 2]);
    }

    #[test]
    fn fft_934_joins_two_padded_columns() {
        // 467 - 1 = 2 * 233 would need another large-prime pass.
        let plan = Plan::try_new(934, 4, 8).unwrap();
        assert!(matches!(plan.first, FirstPass::PaddedRader));
        assert_eq!(plan.radices.as_slice(), &[467, 2]);
    }

    #[test]
    fn equal_cost_keeps_the_first_choice() {
        let first = PartialPlan::first(12, FirstPass::Lanes, 10);
        let join = PartialPlan {
            pass: Pass::Join { input_index: 0 },
            ..first
        };
        let best = join.choose_cheaper(Some(first));
        assert!(matches!(best.pass, Pass::First(FirstPass::Lanes)));
    }

    #[test]
    fn a_reachable_block_is_not_a_complete_fft() {
        assert!(Plan::try_new(211, 4, 8).is_some());
        assert!(Plan::try_new(211 * 211, 4, 8).is_none());
    }

    #[test]
    fn rejects_plans_that_exceed_the_block_table() {
        // These lengths have 288 and 576 divisors, including 1.
        assert!(Plan::try_new(1_441_440, 4, 8).is_some());
        assert!(Plan::try_new(21_621_600, 4, 8).is_none());
    }

    #[test]
    fn only_the_first_pass_can_handle_a_prime_above_200() {
        let plan = Plan::try_new(211 * 199, 4, 8).unwrap();
        assert_eq!(plan.radices.as_slice(), &[211, 199]);
    }

    #[test]
    #[cfg_attr(miri, ignore)]
    fn every_length_to_20000_has_a_plan() {
        let step = if cfg!(debug_assertions) { 97 } else { 1 };
        for fft_len in (crate::MAX_TUNED_LEN + 1..=20_000)
            .step_by(step)
            .chain([2879, 9839])
        {
            for (lanes, bytes) in [(1, 16), (2, 16), (4, 16), (8, 16), (1, 8), (4, 8), (8, 8)] {
                assert!(
                    Plan::try_new(fft_len, lanes, bytes).is_some(),
                    "{fft_len} with {lanes} lanes"
                );
            }
        }
    }
}
