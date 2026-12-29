//! The passes after the first, which run in place.
use super::lanes::{StageVector, arrange};
use super::plan::{FirstPass, MAX_PASSES, Plan, expect_plan};
use super::radix::{Port, radix_transform};
use super::tables::{Tables, root_counts};
use crate::with_const::with_const;
use crate::{Complex, FftScalar};
use core::mem::MaybeUninit;

// Early passes finish one block of this size before the next.
const CACHE_BYTES: usize = 16 * 1024;

// Up to here, constant lengths gain more than blocking for the cache.
const FIXED_BYTES: usize = 64 * 1024;

/// Every pass after the first. Only used as a constant.
#[allow(clippy::large_enum_variant)]
pub(super) enum LaterPasses<T: FftScalar, const N: usize> {
    /// Compiled for each step of length N.
    Fixed {
        count: usize,
        passes: [FixedPass<T, N>; MAX_FIXED],
    },
    Shared(SharedPasses<T>),
}

const MAX_FIXED: usize = 5;

type FixedPass<T, const N: usize> = fn(&mut [Complex<T>; N], &Tables<T, N>);

pub(super) struct SharedPasses<T: FftScalar> {
    count: usize,
    /// Passes whose blocks fit in the cache, or 0 if all of the data does.
    early: usize,
    steps: [(SharedPass<T>, Step); MAX_PASSES],
}

type SharedPass<T> = fn(&mut [Complex<T>], usize, &[Complex<T>], &[Complex<T>]);

#[derive(Copy, Clone)]
struct Step {
    /// Lengths before and after the pass.
    len: usize,
    joined: usize,
    /// Ranges of the tables.
    twiddles: (usize, usize),
    edges: (usize, usize),
}

impl Step {
    /// Pass s of the plan. Pass 0 only fills unused entries.
    const fn new<T: FftScalar, V: StageVector<T, W>, const W: usize>(
        plan: &Plan,
        s: usize,
    ) -> Self {
        let mut step = Self {
            len: 1,
            joined: plan.radices[0],
            twiddles: (0, 0),
            edges: (0, 0),
        };
        let mut i = 1;
        while i <= s {
            let radix = plan.radices[i];
            let len = step.joined;
            let (twiddles, edges) = root_counts(len, radix, W, V::ROWS);
            step = Self {
                len,
                joined: len * radix,
                twiddles: (step.twiddles.1, step.twiddles.1 + twiddles),
                edges: (step.edges.1, step.edges.1 + edges),
            };
            i += 1;
        }
        step
    }

    #[inline(always)]
    fn roots<'a, T: FftScalar, const N: usize>(
        &self,
        tables: &'a Tables<T, N>,
    ) -> (&'a [Complex<T>], &'a [Complex<T>]) {
        (
            &tables.twiddles.as_flattened()[self.twiddles.0..self.twiddles.1],
            &tables.edges.as_flattened()[self.edges.0..self.edges.1],
        )
    }
}

/// Turns the choices for pass s into const arguments.
macro_rules! with_pass {
    (const $R:ident, $SPLIT_IN:ident, $SPLIT_OUT:ident, $OVERLAP:ident = $plan:expr, $s:expr; $body:expr) => {{
        let split_in = split_after::<T, V, W>($plan, $s - 1);
        let split_out = split_after::<T, V, W>($plan, $s);
        let overlap = !$plan.length_before($s).is_multiple_of(W);
        with_const!(const $R = $plan.radices[$s]; match (split_in, split_out, overlap) {
            (true, true, false) => with_pass!(@const $SPLIT_IN = true, $SPLIT_OUT = true, $OVERLAP = false; $body),
            (true, false, false) => with_pass!(@const $SPLIT_IN = true, $SPLIT_OUT = false, $OVERLAP = false; $body),
            (false, true, false) => with_pass!(@const $SPLIT_IN = false, $SPLIT_OUT = true, $OVERLAP = false; $body),
            (false, false, false) => with_pass!(@const $SPLIT_IN = false, $SPLIT_OUT = false, $OVERLAP = false; $body),
            (false, false, true) => with_pass!(@const $SPLIT_IN = false, $SPLIT_OUT = false, $OVERLAP = true; $body),
            _ => panic!("split passes need whole vectors"),
        })
    }};
    (@const $($NAME:ident = $value:literal),*; $body:expr) => {{
        $(const $NAME: bool = $value;)*
        $body
    }};
}

impl<T: FftScalar, const N: usize> LaterPasses<T, N> {
    pub(super) const fn new<V: StageVector<T, W>, const W: usize, const INVERSE: bool>() -> Self {
        let plan = &expect_plan::<T>(N, W);
        // Not on microcontrollers, to save flash.
        let fixed = cfg!(any(target_arch = "x86_64", target_arch = "aarch64"))
            && N * size_of::<Complex<T>>() <= FIXED_BYTES
            && plan.passes <= MAX_FIXED + 1;
        if !fixed {
            return Self::Shared(SharedPasses::new::<V, W, INVERSE>(N));
        }
        let unused: FixedPass<T, N> = |_, _| unreachable!();
        let mut passes = [unused; MAX_FIXED];
        let mut s = 1;
        while s < plan.passes {
            passes[s - 1] = with_pass!(const R, SPLIT_IN, SPLIT_OUT, OVERLAP = plan, s; match s {
                1 => fixed_pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, OVERLAP, N, 1>,
                2 => fixed_pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, OVERLAP, N, 2>,
                3 => fixed_pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, OVERLAP, N, 3>,
                4 => fixed_pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, OVERLAP, N, 4>,
                5 => fixed_pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, OVERLAP, N, 5>,
                _ => panic!("too many passes for a short transform"),
            });
            s += 1;
        }
        Self::Fixed {
            count: s - 1,
            passes,
        }
    }

    /// Run in place, on samples in block order.
    #[inline(always)]
    pub(super) fn run(&self, tables: &Tables<T, N>, y: &mut [Complex<T>; N]) {
        match self {
            Self::Fixed { count, passes } => {
                for pass in &passes[..*count] {
                    pass(y, tables);
                }
            }
            Self::Shared(passes) => passes.run(tables, y),
        }
    }
}

impl<T: FftScalar> SharedPasses<T> {
    /// Every pass after the first, for length n.
    pub(super) const fn new<V: StageVector<T, W>, const W: usize, const INVERSE: bool>(
        n: usize,
    ) -> Self {
        let plan = &expect_plan::<T>(n, W);
        let unused: SharedPass<T> = |_, _, _, _| unreachable!();
        let mut steps = [(unused, Step::new::<T, V, W>(plan, 0)); MAX_PASSES];
        let limit = CACHE_BYTES / size_of::<Complex<T>>();
        let mut early = 0;
        let mut s = 1;
        while s < plan.passes {
            let step = Step::new::<T, V, W>(plan, s);
            let pass: SharedPass<T> = with_pass!(const R, SPLIT_IN, SPLIT_OUT, OVERLAP = plan, s;
            if step.len < W {
                select_short::<T, V, W, R, INVERSE>(step.len)
            } else {
                shared_pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, OVERLAP>
            });
            steps[s - 1] = (pass, step);
            if n > limit && step.joined <= limit {
                early = s;
            }
            s += 1;
        }
        Self {
            count: s - 1,
            early,
            steps,
        }
    }

    /// Run in place, on samples in block order.
    #[inline(always)]
    pub(super) fn run<const N: usize>(&self, tables: &Tables<T, N>, y: &mut [Complex<T>]) {
        let run = |(pass, step): &(SharedPass<T>, Step), data: &mut [Complex<T>]| {
            let (twiddles, edges) = step.roots(tables);
            pass(data, step.len, twiddles, edges);
        };
        let (early, late) = self.steps[..self.count].split_at(self.early);
        // Finish these passes on one block before the next.
        if let Some((_, last)) = early.last() {
            for block in y.chunks_exact_mut(last.joined) {
                for step in early {
                    run(step, block);
                }
            }
        }
        for step in late {
            run(step, y);
        }
    }
}

/// Whether pass s leaves real and imaginary parts apart in memory. The last pass
/// never does, since it writes the result.
const fn split_after<T: FftScalar, V: StageVector<T, W>, const W: usize>(
    plan: &Plan,
    s: usize,
) -> bool {
    if !V::SPLIT || s + 1 == plan.passes {
        false
    } else if s == 0 {
        // Standalone kernels always finish interleaved.
        matches!(plan.first, FirstPass::Lanes) && plan.radices[0].is_multiple_of(W)
    } else {
        plan.length_before(s).is_multiple_of(W)
    }
}

/// `pass` compiled for step S of length N, which short transforms need.
#[inline(never)]
fn fixed_pass<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const OVERLAP: bool,
    const N: usize,
    const S: usize,
>(
    data: &mut [Complex<T>; N],
    tables: &Tables<T, N>,
) {
    let step = const { Step::new::<T, V, W>(&expect_plan::<T>(N, W), S) };
    let (twiddles, edges) = step.roots(tables);
    let run: SharedPass<T> = const {
        let len = expect_plan::<T>(N, W).length_before(S);
        if len < W {
            select_short::<T, V, W, R, INVERSE>(len)
        } else {
            pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, OVERLAP>
        }
    };
    run(data, step.len, twiddles, edges);
}

/// `pass` for any length.
#[inline(never)]
fn shared_pass<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const OVERLAP: bool,
>(
    data: &mut [Complex<T>],
    len: usize,
    twiddles: &[Complex<T>],
    edges: &[Complex<T>],
) {
    pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, OVERLAP>(data, len, twiddles, edges);
}

/// One butterfly on W adjacent columns, whose R inputs are `stride` apart.
/// SPLIT_IN and SPLIT_OUT describe the memory layout.
/// Only the overlapping group buffers its R bins. Full groups write directly
/// to the block and take an empty buffer.
struct Group<
    'a,
    T: FftScalar,
    V,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const BUFFERED_BINS: usize,
> {
    data: *mut Complex<T>,
    stride: usize,
    roots: &'a [[Complex<T>; W]],
    bins: &'a mut [V; BUFFERED_BINS],
}
impl<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const BUFFERED_BINS: usize,
> Port<V> for Group<'_, T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, BUFFERED_BINS>
{
    #[inline(always)]
    fn read(&self, r: usize) -> V {
        debug_assert!(r < R);
        // SAFETY: `pass` checks that all R chunks of W samples are in bounds.
        let x = unsafe { &*self.data.add(r * self.stride).cast::<[Complex<T>; W]>() };
        let x = if SPLIT_IN {
            V::load_split(x)
        } else {
            V::load(x)
        };
        if r == 0 {
            x
        } else {
            let at = (r - 1) * V::ROWS;
            x.rotate::<INVERSE>(&self.roots[at..])
        }
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        debug_assert!(k < R);
        if BUFFERED_BINS != 0 {
            self.bins[k] = v;
            return;
        }
        // SAFETY: As in `read`. The port has exclusive access to the data.
        let out = unsafe { &mut *self.data.add(k * self.stride).cast::<[Complex<T>; W]>() };
        if SPLIT_OUT {
            v.store_split(out);
        } else {
            v.store(out);
        }
    }
}

/// Join R transforms of length `len >= W` in every block of `len * R` samples.
#[inline(always)]
fn pass<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const OVERLAP: bool,
>(
    data: &mut [Complex<T>],
    len: usize,
    twiddles: &[Complex<T>],
    edges: &[Complex<T>],
) {
    let mut work = [MaybeUninit::uninit(); R];
    let roots_per_group = (R - 1) * V::ROWS * W;
    assert!(len >= W && twiddles.len() == len / W * roots_per_group);
    debug_assert!(OVERLAP != len.is_multiple_of(W));
    assert!(!OVERLAP || edges.len() == roots_per_group);

    // `chunks_exact` divides, which is slow for short transforms.
    let mut rest = data;
    while let Some((block, after)) = rest.split_at_mut_checked(len * R) {
        rest = after;
        let start = block.as_mut_ptr();
        let mut bins = [V::zero(); R];

        // For len = 6 and W = 4, read columns 2..6 before overwriting 0..4.
        if OVERLAP {
            let mut edge = Group::<T, V, W, R, INVERSE, false, false, R> {
                // SAFETY: W < len, and every chunk ends with its row.
                data: unsafe { start.add(len - W) },
                stride: len,
                roots: edges.as_chunks::<W>().0,
                bins: &mut bins,
            };
            radix_transform::<T, V, W, R, INVERSE, _>(&mut edge, &mut work);
        }

        // Keep one loop for all full groups. Splitting by edge type can
        // duplicate large radix kernels in the generated code.
        for g in 0..len / W {
            // SAFETY: The length check above covers every full group.
            let roots =
                unsafe { twiddles.get_unchecked(g * roots_per_group..(g + 1) * roots_per_group) };
            let mut port = Group::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, 0> {
                // SAFETY: g < len / W, so each chunk stays inside its row.
                data: unsafe { start.add(g * W) },
                stride: len,
                roots: roots.as_chunks::<W>().0,
                bins: &mut [],
            };
            radix_transform::<T, V, W, R, INVERSE, _>(&mut port, &mut work);
        }

        if OVERLAP {
            let mut edge = Group::<T, V, W, R, INVERSE, false, false, 0> {
                // SAFETY: As for the first `edge`.
                data: unsafe { start.add(len - W) },
                stride: len,
                roots: &[],
                bins: &mut [],
            };
            for (r, &v) in bins.iter().enumerate() {
                edge.write(r, v);
            }
        }
    }
}

/// `short_pass` for a length below W.
const fn select_short<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
>(
    len: usize,
) -> SharedPass<T> {
    with_const!(const LEN = len; short_pass::<T, V, W, R, INVERSE, LEN>)
}

/// `pass` for fewer than W columns, which are padded. Unused arguments match `SharedPass`.
#[inline(never)]
fn short_pass<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const LEN: usize,
>(
    data: &mut [Complex<T>],
    _len: usize,
    _twiddles: &[Complex<T>],
    edges: &[Complex<T>],
) {
    let zero = Complex::new(T::zero(), T::zero());
    let edges = edges.as_chunks::<LEN>().0;
    assert!(edges.len() == R - 1);
    let mut work = [MaybeUninit::uninit(); R];
    let mut rest = data;
    while let Some((block, after)) = rest.split_at_mut_checked(LEN * R) {
        rest = after;
        let block = block.as_chunks_mut::<LEN>().0;
        let mut bins = [V::zero(); R];
        let mut row = [zero; W];
        for (r, v) in bins.iter_mut().enumerate() {
            row[..LEN].copy_from_slice(&block[r]);
            *v = V::load(&row);
            if r > 0 {
                let edge = &edges[r - 1];
                let roots: [_; W] =
                    core::array::from_fn(|i| *edge.get(V::ORDER[i]).unwrap_or(&zero));
                *v = v.rotate::<INVERSE>(&arrange(&roots, V::SPLIT));
            }
        }
        radix_transform::<T, V, W, R, INVERSE, _>(&mut bins, &mut work);
        for (r, v) in bins.iter().enumerate() {
            v.store(&mut row);
            block[r].copy_from_slice(&row[..LEN]);
        }
    }
}
