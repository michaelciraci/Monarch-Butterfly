//! Prime lengths, and 9.
pub(crate) mod broadcast;
pub(crate) mod cyclic;
mod rader;

pub(crate) use rader::{Rader, padded_len};

use crate::Complex;
use crate::factors::Below;

/// One column of an N-row input. A standalone transform has just one column.
#[derive(Clone, Copy)]
pub(crate) struct Column<'a, T, const N: usize, const LEN: usize> {
    data: &'a [Complex<T>; LEN],
    column: usize,
}

impl<'a, T, const N: usize, const LEN: usize> Column<'a, T, N, LEN> {
    #[inline(always)]
    pub(crate) fn new(data: &'a [Complex<T>; LEN], column: usize) -> Self {
        const { assert!(LEN.is_multiple_of(N)) }
        assert!(column < LEN / N);
        Self { data, column }
    }

    #[inline(always)]
    pub(crate) fn get(&self, row: Below<N>) -> &'a Complex<T> {
        // The constructor checks the column. The minimum makes that bound visible to LLVM.
        let stride = LEN / N;
        &self.data[row.get() * stride + self.column.min(stride - 1)]
    }
}
