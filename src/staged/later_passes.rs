//! The passes after the first, which run in place.
use super::columns;
use super::lanes::{StageVector, arrange_for};
use super::plan::{MAX_PASSES, Plan};
use super::radix::{Port, Radix, Work};
use super::tables::{StagedTables, Tables, root_counts};
use crate::with_const::with_const;
use crate::{Complex, FftScalar};
use core::marker::PhantomData;
use core::mem::MaybeUninit;

// Early passes finish one block of this size before the next.
const CACHE_BYTES: usize = 16 * 1024;

// Up to this buffer size, fixed pass lengths save more time than cache blocking.
const FIXED_BYTES: usize = 64 * 1024;

type PassFn<T> = fn(&mut [Complex<T>], usize, &[Complex<T>], &[Complex<T>]);

/// The plan, and a kernel for each of its passes.
pub(super) struct LaterPasses<T: FftScalar> {
    count: usize,
    /// Passes that finish one block before the next, or 0 for short transforms.
    early: usize,
    steps: [(PassFn<T>, Step); MAX_PASSES],
}

#[derive(Copy, Clone)]
struct Step {
    /// Samples in each input block.
    len: usize,
    /// Samples in the output block (`len * radix`).
    joined: usize,
    /// Ranges of the tables.
    twiddles: (usize, usize),
    edges: (usize, usize),
}

impl Step {
    /// The first pass produces blocks without consuming any twiddles.
    const fn first(plan: &Plan) -> Self {
        Self {
            len: 1,
            joined: plan.first_radix(),
            twiddles: (0, 0),
            edges: (0, 0),
        }
    }

    /// Join `radix` previous blocks. Each table continues where the last pass ended.
    const fn next(self, radix: usize, width: usize, rows: usize) -> Self {
        let len = self.joined;
        let (twiddles, edges) = root_counts(len, radix, width, rows);
        Self {
            len,
            joined: len * radix,
            twiddles: (self.twiddles.1, self.twiddles.1 + twiddles),
            edges: (self.edges.1, self.edges.1 + edges),
        }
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
        let split_in = V::SPLIT && $plan.can_split_after($s - 1, W);
        let split_out = V::SPLIT && $plan.can_split_after($s, W);
        let overlap = !$plan.length_before($s).is_multiple_of(W);
        with_const!(const $R = $plan.radix($s); match (split_in, split_out, overlap) {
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

impl<T: FftScalar> LaterPasses<T> {
    pub(super) const fn new<
        V: StageVector<T, W>,
        const W: usize,
        const N: usize,
        const INVERSE: bool,
        const LEVEL: usize,
    >() -> Self {
        let n = StagedTables::<T, V, W, N, LEVEL>::LEN;
        let plan = &Plan::new::<T>(n, W);
        let mut step = Step::first(plan);
        let unused: PassFn<T> = |_, _, _, _| unreachable!();
        let mut steps = [(unused, step); MAX_PASSES];
        let fixed = n * size_of::<Complex<T>>() <= FIXED_BYTES;
        let limit = CACHE_BYTES / size_of::<Complex<T>>();
        let mut early = 0;
        let mut s = 1;
        while s < plan.pass_count() {
            step = step.next(plan.radix(s), W, V::ROWS);
            let pass = with_pass!(const R, SPLIT_IN, SPLIT_OUT, OVERLAP = plan, s;
                Pass::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, OVERLAP>::kernel::<N, LEVEL>(s, step.len, fixed));
            steps[s - 1] = (pass, step);
            if !fixed && step.joined <= limit {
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
        let run = |(pass, step): &(PassFn<T>, Step), data: &mut [Complex<T>]| {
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

/// One butterfly on W adjacent columns, whose R inputs are `stride` apart.
/// SPLIT_IN and SPLIT_OUT describe the memory layout.
struct Group<
    'a,
    T: FftScalar,
    V,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
> {
    block: &'a mut [Complex<T>],
    column: usize,
    stride: usize,
    roots: &'a [[Complex<T>; W]],
    vector: PhantomData<V>,
}
impl<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
> Port<V> for Group<'_, T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT>
{
    #[inline(always)]
    fn read(&self, r: usize) -> V {
        debug_assert!(r < R);
        let start = r * self.stride + self.column;
        // SAFETY: `Pass::run` ensures column + W <= stride and block.len() == R * stride.
        let x = unsafe { self.block.get_unchecked(start..start + W) };
        let x = x.as_array::<W>().unwrap();
        let x = if SPLIT_IN {
            V::load_split(x)
        } else {
            V::load(x)
        };
        if r == 0 {
            x
        } else {
            // The minimum helps LLVM elide the bounds check.
            let at = (r - 1).min(R - 2) * V::ROWS;
            x.rotate::<INVERSE>(&self.roots[at..])
        }
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        debug_assert!(k < R);
        let start = k * self.stride + self.column;
        // SAFETY: As in `read`, the W samples are within row k.
        let out = unsafe { self.block.get_unchecked_mut(start..start + W) };
        let out = out.as_mut_array::<W>().unwrap();
        if SPLIT_OUT {
            v.store_split(out);
        } else {
            v.store(out);
        }
    }
}

/// The last W columns, which overlap the last full group. Buffers the bins, because
/// the full groups still have to read some of these samples.
struct Edge<'a, T: FftScalar, V, const W: usize, const R: usize, const INVERSE: bool> {
    group: Group<'a, T, V, W, R, INVERSE, false, false>,
    bins: &'a mut [V; R],
}
impl<T: FftScalar, V: StageVector<T, W>, const W: usize, const R: usize, const INVERSE: bool>
    Port<V> for Edge<'_, T, V, W, R, INVERSE>
{
    #[inline(always)]
    fn read(&self, r: usize) -> V {
        self.group.read(r)
    }
    #[inline(always)]
    fn write(&mut self, k: usize, v: V) {
        self.bins[k] = v;
    }
}

/// One pass of radix R on W columns at a time. SPLIT_IN, SPLIT_OUT and OVERLAP come
/// from `with_pass`.
struct Pass<
    T,
    V,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const OVERLAP: bool,
>(PhantomData<(T, V)>);

impl<
    T: FftScalar,
    V: StageVector<T, W>,
    const W: usize,
    const R: usize,
    const INVERSE: bool,
    const SPLIT_IN: bool,
    const SPLIT_OUT: bool,
    const OVERLAP: bool,
> Pass<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT, OVERLAP>
{
    /// The kernel for pass s. A constant length is faster, but takes more code.
    const fn kernel<const N: usize, const LEVEL: usize>(
        s: usize,
        len: usize,
        fixed: bool,
    ) -> PassFn<T> {
        match s {
            _ if len < W => Self::short(len),
            1 if fixed => Self::run_fixed::<N, LEVEL, 1>,
            2 if fixed => Self::run_fixed::<N, LEVEL, 2>,
            3 if fixed => Self::run_fixed::<N, LEVEL, 3>,
            4 if fixed => Self::run_fixed::<N, LEVEL, 4>,
            _ => Self::run_shared,
        }
    }

    const fn short(len: usize) -> PassFn<T> {
        with_const!(const LEN = len; Self::run_short::<LEN>)
    }

    /// `run_shared` with the length of pass S as a constant.
    #[inline(never)]
    fn run_fixed<const N: usize, const LEVEL: usize, const S: usize>(
        data: &mut [Complex<T>],
        _len: usize,
        twiddles: &[Complex<T>],
        edges: &[Complex<T>],
    ) {
        let (n, len) = const {
            let n = StagedTables::<T, V, W, N, LEVEL>::LEN;
            (n, Plan::new::<T>(n, W).length_before(S))
        };
        Self::run::<true>(&mut data[..n], len, twiddles, edges);
    }

    /// Takes the block length at runtime, so that different FFTs can share code.
    #[inline(never)]
    fn run_shared(
        data: &mut [Complex<T>],
        len: usize,
        twiddles: &[Complex<T>],
        edges: &[Complex<T>],
    ) {
        Self::run::<false>(data, len, twiddles, edges);
    }

    /// Join R transforms of length `len >= W` in every block of `len * R` samples.
    #[inline(always)]
    fn run<const FIXED: bool>(
        data: &mut [Complex<T>],
        len: usize,
        twiddles: &[Complex<T>],
        edges: &[Complex<T>],
    ) {
        let roots_per_group = (R - 1) * V::ROWS * W;
        assert!(len >= W);
        assert!(twiddles.len() == len / W * roots_per_group);
        debug_assert!(OVERLAP != len.is_multiple_of(W));
        assert!(!OVERLAP || edges.len() == roots_per_group);

        if W == 1 {
            Self::run_columns::<FIXED>(data, len, twiddles);
        } else {
            let mut work = [MaybeUninit::uninit(); R];
            // `chunks_exact` divides, which is slow for short transforms.
            let mut rest = data;
            while let Some((block, after)) = rest.split_at_mut_checked(len * R) {
                rest = after;
                if OVERLAP {
                    // For len = 6 and W = 4, read columns 2..6 before overwriting 0..4.
                    let mut bins = [V::zero(); R];
                    Self::read_edge(block, len, edges, &mut bins, &mut work);
                    for (g, roots) in twiddles.chunks_exact(roots_per_group).enumerate() {
                        Self::full_group(block, len, g, roots, &mut work);
                    }
                    Self::write_edge(block, len, &bins);
                } else {
                    for (g, roots) in twiddles.chunks_exact(roots_per_group).enumerate() {
                        Self::full_group(block, len, g, roots, &mut work);
                    }
                }
            }
        }
    }

    /// `run` for one lane.
    #[inline(always)]
    fn run_columns<const FIXED: bool>(
        data: &mut [Complex<T>],
        len: usize,
        twiddles: &[Complex<T>],
    ) {
        let mut rest = data;
        while let Some((block, after)) = rest.split_at_mut_checked(len * R) {
            rest = after;
            columns::Join::<T, R, INVERSE, SPLIT_IN, SPLIT_OUT, FIXED> {
                block,
                len,
                twiddles,
            }
            .run();
        }
    }

    /// Columns g * W to (g + 1) * W. The callers hold the loop, because moving it here
    /// made radix 14 up to 5% slower on AArch64.
    #[inline(always)]
    fn full_group(
        block: &mut [Complex<T>],
        len: usize,
        g: usize,
        roots: &[Complex<T>],
        work: &mut Work<V, R>,
    ) {
        let mut group = Group::<T, V, W, R, INVERSE, SPLIT_IN, SPLIT_OUT> {
            block,
            column: g * W,
            stride: len,
            roots: roots.as_chunks::<W>().0,
            vector: PhantomData,
        };
        Radix::<V, R, INVERSE>::run(&mut group, work);
    }

    #[inline(always)]
    fn read_edge(
        block: &mut [Complex<T>],
        len: usize,
        edges: &[Complex<T>],
        bins: &mut [V; R],
        work: &mut Work<V, R>,
    ) {
        let group = Group::<T, V, W, R, INVERSE, false, false> {
            block,
            column: len - W,
            stride: len,
            roots: edges.as_chunks::<W>().0,
            vector: PhantomData,
        };
        Radix::<V, R, INVERSE>::run(&mut Edge { group, bins }, work);
    }

    #[inline(always)]
    fn write_edge(block: &mut [Complex<T>], len: usize, bins: &[V; R]) {
        let mut group = Group::<T, V, W, R, INVERSE, false, false> {
            block,
            column: len - W,
            stride: len,
            roots: &[],
            vector: PhantomData,
        };
        for (r, &v) in bins.iter().enumerate() {
            group.write(r, v);
        }
    }

    /// `run` for fewer than W columns, which are padded. Unused arguments match `PassFn`.
    #[inline(never)]
    fn run_short<const LEN: usize>(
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
                    *v = v.rotate::<INVERSE>(&arrange_for::<T, V, W>(&roots));
                }
            }
            Radix::<V, R, INVERSE>::run(&mut bins, &mut work);
            for (r, v) in bins.iter().enumerate() {
                v.store(&mut row);
                block[r].copy_from_slice(&row[..LEN]);
            }
        }
    }
}

/// A fifth join would silently use the shared kernel even below FIXED_BYTES.
#[test]
#[cfg_attr(miri, ignore)]
fn short_plans_need_at_most_four_joins() {
    for bytes in [size_of::<Complex<f32>>(), size_of::<Complex<f64>>()] {
        for width in [1, 2, 4, 8] {
            for n in 2..=FIXED_BYTES / bytes {
                if let Some(plan) = Plan::try_new(n, width, bytes) {
                    assert!(
                        plan.pass_count() - 1 <= 4,
                        "N={n}, W={width}, bytes={bytes}"
                    );
                }
            }
        }
    }
}
