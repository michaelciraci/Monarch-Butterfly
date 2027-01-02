//! What each kind of pass costs, to compare plans.
//!
//! Costs are relative time per point of the transform.
use super::radix::has_rader;
use crate::factors::{is_prime, radix_sum};
use crate::simd::ARM;

const AVX512: bool = crate::simd::X86 && cfg!(target_feature = "avx512f");
const VECTOR_BYTES: usize = if AVX512 { 64 } else { 32 };
const REGISTERS: usize = if ARM || AVX512 { 32 } else { 16 };

// Of the L1 data cache.
const CACHE_WAY_BYTES: usize = if ARM { 16384 } else { 4096 };
const CACHE_WAYS: usize = if ARM { 4 } else { 8 };

const MIN_SOLO_LEN: usize = 29;

pub(super) const fn has_solo(radix: usize) -> bool {
    matches!(radix, MIN_SOLO_LEN..=crate::MAX_TUNED_LEN) && is_prime(radix)
}

#[derive(Copy, Clone)]
pub(super) struct CostModel {
    pub(super) lanes: usize,
    /// Size of a sample.
    pub(super) bytes: usize,
}

impl CostModel {
    // Weights, fitted together to timings, so only their ratios matter.

    /// Per unit of `radix_sum`.
    const ARITHMETIC: usize = 20;
    /// A twiddle, a load and a store.
    const MEMORY: usize = 60;
    const RADIX_2: usize = 10;

    // Values that do not fit in registers. The first three are per excess register,
    // shared by the points of the butterfly.
    const SPLIT_SPILL: usize = 40;
    const COLUMN_SPILL: usize = 60;
    const DIRECT_SUM_SPILL: usize = 280;
    const FACTORED_SPILL: usize = 32;
    const LONG_COMPOSITE: usize = 60;

    /// Per loop over the columns.
    const LOOP_START: usize = 30;
    /// Per row missing from a full vector.
    const MISSING_ROW: usize = 30;
    /// Joining values that cannot stay split between passes.
    const JOIN: usize = 40;
    /// Multiplies the butterfly when padded copies stall.
    const PADDED_STALL: usize = 5;

    const SOLO: usize = 560;
    const SOLO_PER_ROW: usize = 12;
    /// A product and three permutations.
    const LARGE: usize = 700;

    // Decide between orders of the same radices.
    const INTERLEAVED_TIE: usize = 10;
    const SPLIT_TIE: usize = 5;

    pub(super) const fn first_pass(self, n: usize, radix: usize) -> usize {
        // Round up because the last vector may repeat some columns.
        let columns = n / radix;
        self.butterfly(radix) * columns.next_multiple_of(self.lanes) / columns
            + self.partial_rows(radix)
            + self.loop_start(columns)
            + self.tie_break(radix)
    }

    pub(super) const fn solo_pass(self, radix: usize) -> usize {
        Self::SOLO + Self::SOLO_PER_ROW * radix + self.tie_break(radix)
    }

    /// `inner` is the cost of the convolution's FFT, which runs twice.
    pub(super) const fn rader_pass(self, radix: usize, len: usize, inner: usize) -> usize {
        // Costs are per point, and the convolution can be longer than the column.
        let cost = 2 * inner * len / radix + Self::LARGE;
        // Padding needs more stack and its cost is often underestimated, so only use it
        // for clear gains.
        if len > radix { cost * 7 / 4 } else { cost }
    }

    /// Join `radix` blocks. Each lane handles one position within the blocks.
    pub(super) const fn later_pass(self, radix: usize, len: usize) -> usize {
        if self.lanes == 1 {
            // The last chunk can be too short to vectorize.
            let short = len % super::columns::CHUNK;
            self.butterfly(radix) * (len + short) / (2 * len)
        } else if len < self.lanes {
            // With radices [3, 5], each block has three bins, so a fourth lane sits idle.
            Self::PADDED_STALL * self.butterfly(radix)
        } else {
            let joined = if ARM && !len.is_multiple_of(self.lanes) {
                Self::JOIN
            } else {
                0
            };
            let work = self.butterfly(radix) * len.next_multiple_of(self.lanes) / len
                + self.loop_start(len)
                + joined;
            // Rows this far apart share cache sets.
            if (len * self.bytes).is_multiple_of(CACHE_WAY_BYTES) && radix > CACHE_WAYS {
                work * 3 / 2
            } else {
                work
            }
        }
    }

    const fn butterfly(self, radix: usize) -> usize {
        let short = if self.lanes > 1 && radix == 2 {
            Self::RADIX_2
        } else {
            0
        };
        Self::ARITHMETIC * radix_sum(radix) + Self::MEMORY + self.register_spills(radix) + short
    }

    const fn register_spills(self, radix: usize) -> usize {
        // Split values take two registers each. Both kinds need two spare.
        let interleaved = self.is_interleaved();
        let needed = if interleaved { radix } else { 2 * radix } + 2;
        let excess = needed.saturating_sub(REGISTERS);
        if !interleaved {
            let composite = radix.is_multiple_of(2) || ARM && !is_prime(radix);
            let long = if self.lanes > 1 && radix >= 16 && composite {
                Self::LONG_COMPOSITE
            } else {
                0
            };
            let spill = if self.lanes == 1 {
                Self::COLUMN_SPILL
            } else {
                Self::SPLIT_SPILL
            };
            spill * excess / radix + long
        } else if excess == 0 {
            0
        } else if radix.is_multiple_of(2) || has_rader(radix) {
            Self::FACTORED_SPILL
        } else {
            Self::DIRECT_SUM_SPILL * excess / radix
        }
    }

    const fn loop_start(self, columns: usize) -> usize {
        if self.is_interleaved() {
            Self::LOOP_START / columns
        } else {
            0
        }
    }

    const fn partial_rows(self, rows: usize) -> usize {
        Self::MISSING_ROW * (rows.next_multiple_of(self.lanes) - rows) / rows
    }

    const fn tie_break(self, first_radix: usize) -> usize {
        if self.is_interleaved() {
            if first_radix == 16 {
                Self::INTERLEAVED_TIE
            } else {
                0
            }
        } else if self.fills_vector() && (first_radix == 4 || has_solo(first_radix)) {
            Self::SPLIT_TIE
        } else {
            0
        }
    }

    const fn is_interleaved(self) -> bool {
        crate::simd::X86 && cfg!(target_feature = "avx") && self.fills_vector()
    }

    const fn fills_vector(self) -> bool {
        self.lanes * self.bytes == VECTOR_BYTES
    }
}
