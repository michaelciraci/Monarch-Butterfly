//! Mixed-radix column transforms on four interleaved complex samples.
use super::{eight, four, scalar_twiddle, sixteen, Complex, FftRoots, FftScalar, Row, SimdBackend};
use crate::factors::factorize;
use core::array::from_fn;

#[cfg(any(target_arch = "x86_64", test, target_arch = "aarch64"))]
pub(crate) mod composite;
mod coprime;
mod single;

// One catalogue for both passes. Stable Rust needs literal array sizes at
// each call site, so expand it for planning and for kernel selection.
macro_rules! butterflies {
    ($visit:ident, $at:ident) => {
        $visit! {$at,
            2 => {
                let (a, b) = ($at(0), $at(1));
                [a.add(b), a.sub(b)]
            },
            3 => three::<_, INVERSE>($at(0), $at(1), $at(2)),
            4 => four::<_, INVERSE>(unrolled($at)),
            5 => five::<_, N, INVERSE>(from_fn($at)),
            6 => six::<_, INVERSE>(from_fn($at)),
            7 => odd::<_, N, INVERSE, 7, 3>($at),
            8 => eight::<_, INVERSE>(from_fn($at)),
            9 => nine::<_, N, INVERSE>(from_fn($at)),
            10 => ten::<_, N, INVERSE>($at),
            11 => odd::<_, N, INVERSE, 11, 5>($at),
            12 => twelve::<_, INVERSE>($at),
            13 => odd::<_, N, INVERSE, 13, 6>($at),
            14 => coprime::finish::<_, N, INVERSE, 14>($at),
            15 => coprime::finish::<_, N, INVERSE, 15>($at),
            16 => {
                let bins = sixteen::<_, N, INVERSE>(from_fn(|i| from_fn(|j| $at(4 * i + j))));
                from_fn::<_, 16, _>(|k| bins[k % 2][k / 2])
            },
            17 => odd::<_, N, INVERSE, 17, 8>($at),
            18 => coprime::finish::<_, N, INVERSE, 18>($at),
            19 => odd::<_, N, INVERSE, 19, 9>($at),
            20 => coprime::finish::<_, N, INVERSE, 20>($at),
            21 => coprime::finish::<_, N, INVERSE, 21>($at),
            23 => odd::<_, N, INVERSE, 23, 11>($at),
            24 => coprime::finish::<_, N, INVERSE, 24>($at),
            25 => twenty_five::<_, N, INVERSE>($at),
            28 => coprime::finish::<_, N, INVERSE, 28>($at),
            29 => odd::<_, N, INVERSE, 29, 14>($at),
            31 => odd::<_, N, INVERSE, 31, 15>($at),
        }
    };
}

#[cfg(any(target_arch = "x86_64", feature = "planner-audit-short"))]
mod short_first;

pub(crate) mod fused;

macro_rules! sizes {
    ($at:ident, $($size:literal => $bins:expr),+ $(,)?) => { &[$($size),+] };
}
const RADICES: &[usize] = butterflies!(sizes, at);

const fn has_butterfly(radix: usize) -> bool {
    let mut i = 0;
    while i < RADICES.len() {
        if RADICES[i] == radix {
            return true;
        }
        i += 1;
    }
    false
}

// Use the new radix only to fill gaps. Replacing an existing pair can
// also change a Rader caller that uses the same length for convolution.
const fn allow_pair(h: usize, w: usize) -> bool {
    if h == 25 || w == 25 {
        let n = h * w;
        let mut i = 0;
        while i < RADICES.len() {
            let other = RADICES[i];
            let width = n / other;
            if other != 25
                && width != 25
                && width >= 4
                && n.is_multiple_of(other)
                && has_butterfly(width)
            {
                return false;
            }
            i += 1;
        }
    }
    true
}

// Estimate work in units of row operations. Each factor contributes a
// stage, and a partial tile costs as much as a full tile. Break ties by
// keeping the smaller first pass, reducing the number of live input rows.
pub(super) const fn radix(n: usize) -> Option<usize> {
    select(n, 0, None)
}

const fn scheduled_radix(n: usize, lanes: usize) -> Option<usize> {
    let original = radix(n);
    if cfg!(any(target_arch = "aarch64", target_arch = "x86_64")) {
        select(n, lanes, original)
    } else {
        original
    }
}

// Plan Lab measured these short first passes in standalone transforms.
// Rader's two inner calls have different register lifetimes. Keep their
// existing schedule, as well as the separate AVX short-first kernel.
const fn plan_radix(n: usize, lanes: usize, rader_inner: bool) -> Option<usize> {
    if !rader_inner && cfg!(target_arch = "aarch64") {
        match (n, lanes) {
            (18, 2) | (42, 4) => return Some(2),
            (24 | 42, 2) => return Some(3),
            _ => {}
        }
    }
    if !rader_inner
        && cfg!(all(
            target_arch = "x86_64",
            any(feature = "simd-audit-sse2", not(target_feature = "avx"))
        ))
    {
        match (n, lanes) {
            (24 | 42 | 48, 2 | 4) | (30 | 36, 4) => return Some(2),
            (36, 2) | (54, 4) => return Some(3),
            _ => {}
        }
    }
    scheduled_radix(n, lanes)
}

// A zero lane count selects the original four-column model used for
// determining support. A second search ranks eligible native tiles and
// keeps the original plan if none qualify.
const fn select(n: usize, lanes: usize, original: Option<usize>) -> Option<usize> {
    let mut best = original;
    let mut cost = usize::MAX;
    let mut i = 0;
    while i < RADICES.len() {
        let h = RADICES[i];
        i += 1;
        if !n.is_multiple_of(h) {
            continue;
        }
        let w = n / h;
        // The first tile always loads four contiguous samples.
        if w < 4 {
            continue;
        }
        if !has_butterfly(w) || !allow_pair(h, w) {
            continue;
        }
        let score = if lanes == 0 {
            w.div_ceil(4) * h * factorize(h).radix_sum()
                + h.div_ceil(4) * w * factorize(w).radix_sum()
        } else {
            // Paired x86 measurements favor two rows feeding radix 9
            // over both the interleaved and padded three-row plans.
            // SSE2 doubles benefit from the single-column radix-3 path.
            #[cfg(target_arch = "x86_64")]
            if lanes >= 4 && h == 2 && w == 9 {
                return Some(h);
            }
            // Keep the smaller butterfly first to limit live values
            // during the transpose.
            if h > w {
                continue;
            }
            #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
            {
                super::native::tiled::estimate(h, w, lanes, matches!(original, Some(r) if r == h))
            }
            #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
            {
                unreachable!()
            }
        };
        if score < cost {
            best = Some(h);
            cost = score;
        }
    }
    best
}

#[cfg(feature = "plan-lab")]
const LAB_HEIGHT: usize = match option_env!("FFT_LAB_HEIGHT") {
    None => 0,
    Some(s) => {
        let mut height = 0;
        let mut i = 0;
        assert!(!s.is_empty());
        while i < s.len() {
            let b = s.as_bytes()[i];
            assert!(b.is_ascii_digit());
            height = 10 * height + (b - b'0') as usize;
            i += 1;
        }
        height
    }
};

#[cfg(feature = "plan-lab")]
type LabKernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N]);

// Benchmark-only selection for standalone transforms. Leave the normal
// planner in charge when the override is absent, including all-feature builds.
#[cfg(feature = "plan-lab")]
pub(crate) const fn lab_kernel<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
) -> Option<LabKernel<T, N>> {
    macro_rules! forced {
        ($at:ident, $($h:literal => $bins:expr),+ $(,)?) => {
            match LAB_HEIGHT {
                // The harness fills unused const-generic slots with N=1.
                0 => None,
                _ if N == 1 => None,
                1 if has_butterfly(N) => Some(super::direct::<T, N, INVERSE>),
                $($h if N.is_multiple_of($h) && N / $h >= 4 && has_butterfly(N / $h)
                    => Some(plan::<T, N, INVERSE, false, $h, { ($h as usize).div_ceil(4) }>),)+
                _ => panic!("unsupported benchmark plan"),
            }
        };
    }
    butterflies!(forced, at)
}

pub(super) const fn supports(n: usize) -> bool {
    radix(n).is_some()
}

// One vector across all first-pass bins eliminates the intermediate
// split buffers. A wider second butterfly can erase that saving.
#[cfg(all(
    feature = "planner-audit-strip",
    any(target_arch = "aarch64", target_arch = "x86_64")
))]
const fn strip_width(n: usize, lanes: usize) -> Option<usize> {
    if !matches!(lanes, 2 | 4 | 8) || !n.is_multiple_of(lanes) {
        return None;
    }
    let c = n / lanes;
    if c < lanes || !has_butterfly(c) {
        return None;
    }
    if cfg!(feature = "planner-audit-cost") {
        let ordinary_height = plan_radix(n, lanes, false);
        // The unrolled standalone schedule can override the tile factors.
        #[cfg(target_arch = "x86_64")]
        let ordinary_height = if cfg!(all(
            target_feature = "avx",
            not(feature = "simd-audit-sse2")
        )) || crate::planner::sse2_short(n, lanes)
        {
            short_first::selected_height(n, lanes)
        } else {
            ordinary_height
        };
        let Some(h) = ordinary_height else {
            return None;
        };
        let width = n / h;
        let budget = if cfg!(target_arch = "aarch64") {
            32
        } else {
            16
        };
        // Count vector butterfly work and store/reload pairs above
        // the register budget. Debit the ordinary plan for its split
        // intermediate, two components written and read once.
        const fn work(r: usize) -> usize {
            r * factorize(r).radix_sum()
        }
        let passes = c.div_ceil(lanes);
        let strip = passes * work(lanes) + work(c) + 2 * (2 * c + 2 * lanes).saturating_sub(budget);
        let ordinary = width.div_ceil(lanes) * work(h) + h.div_ceil(lanes) * work(width) + 4 * c;
        if strip >= ordinary {
            return None;
        }
    }
    Some(c)
}

#[cfg(all(
    test,
    feature = "planner-audit-strip",
    any(target_arch = "aarch64", target_arch = "x86_64")
))]
#[test]
fn strip_plans_use_complete_vectors_and_available_butterflies() {
    for lanes in [2, 4, 8] {
        let mut selected = 0;
        for n in 1..=crate::MAX_LEN {
            if let Some(c) = strip_width(n, lanes) {
                assert_eq!(n, lanes * c);
                assert!(c >= lanes && RADICES.contains(&c));
                selected += 1;
            } else if !cfg!(feature = "planner-audit-cost") {
                assert!(
                    !n.is_multiple_of(lanes)
                        || n / lanes < lanes
                        || !RADICES.contains(&(n / lanes))
                );
            }
        }
        // A cost model can legitimately keep the original plan throughout.
        if !cfg!(feature = "planner-audit-cost") {
            assert!(selected > 0);
        }
    }
    assert_eq!(strip_width(24, 1), None);
}

// The butterfly catalogue operates on either interleaved or split lanes.
// All lanes use the same coefficient inside a single butterfly.
pub(super) trait MixedValue: super::ButterflyValue {
    type Scalar: FftScalar;
    fn scaled(self, factor: Self::Scalar) -> Self;
    fn mul_add(self, factor: Self::Scalar, acc: Self) -> Self;
    fn mul_root(self, root: Complex<Self::Scalar>) -> Self;
}

impl<T: FftScalar> MixedValue for Row<T> {
    type Scalar = T;
    #[inline(always)]
    fn scaled(self, factor: T) -> Self {
        self.scaled(factor)
    }
    #[inline(always)]
    fn mul_add(self, factor: T, acc: Self) -> Self {
        self.mul_add(factor, acc)
    }
    #[inline(always)]
    fn mul_root(self, root: Complex<T>) -> Self {
        self.mul_roots([root; 4])
    }
}

#[inline(always)]
fn three<V: MixedValue, const INVERSE: bool>(a: V, b: V, c: V) -> [V; 3] {
    let sum = b.add(c);
    let even = sum.mul_add(-V::Scalar::HALF, a);
    let diff = b.sub(c).turn::<INVERSE>();
    if cfg!(feature = "planner-audit-radix3") {
        // Two independent multiply-adds replace one scale and two dependent adds.
        let scale = V::Scalar::SQRT3_OVER_2;
        return [
            a.add(sum),
            diff.mul_add(scale, even),
            diff.mul_add(-scale, even),
        ];
    }
    let odd = diff.scaled(V::Scalar::SQRT3_OVER_2);
    [a.add(sum), even.add(odd), even.sub(odd)]
}

// Good-Thomas with n = 3a + 2b (mod 6) and k indexed by (k mod 2, k mod 3).
#[inline(always)]
fn six<V: MixedValue, const INVERSE: bool>([a, b, c, d, e, f]: [V; 6]) -> [V; 6] {
    let even = three::<_, INVERSE>(a.add(d), c.add(f), e.add(b));
    let odd = three::<_, INVERSE>(a.sub(d), c.sub(f), e.sub(b));
    [even[0], odd[1], even[2], odd[0], even[1], odd[2]]
}

#[inline(always)]
fn load<T: FftScalar, const N: usize>(input: &[Complex<T>; N], offset: usize) -> Row<T> {
    Row(from_fn(|j| input[offset + j]))
}

// Three radix-3 transforms down the columns of a 3×3 matrix, followed by
// three across the rows. Each lane holds an independent 9-point transform.
#[inline(always)]
fn nine<V: MixedValue<Scalar: FftRoots<N>>, const N: usize, const INVERSE: bool>(
    [a, b, c, d, e, f, g, h, i]: [V; 9],
) -> [V; 9] {
    let u = three::<_, INVERSE>(a, d, g);
    let v = three::<_, INVERSE>(b, e, h);
    let w = three::<_, INVERSE>(c, f, i);
    let root = |k: usize| scalar_twiddle::<N, INVERSE, V::Scalar>(k * (N / 9));
    let x = three::<_, INVERSE>(u[0], v[0], w[0]);
    let y = three::<_, INVERSE>(u[1], v[1].mul_root(root(1)), w[1].mul_root(root(2)));
    let z = three::<_, INVERSE>(u[2], v[2].mul_root(root(2)), w[2].mul_root(root(4)));
    [x[0], y[0], z[0], x[1], y[1], z[1], x[2], y[2], z[2]]
}

// Use a 3×4 Good-Thomas permutation. Read from either the
// input matrix or the three transposed tiles of the 12×12 transform.
#[inline(always)]
fn twelve<V: MixedValue, const INVERSE: bool>(at: impl Fn(usize) -> V) -> [V; 12] {
    let a = four::<_, INVERSE>([at(0), at(3), at(6), at(9)]);
    let b = four::<_, INVERSE>([at(4), at(7), at(10), at(1)]);
    let c = four::<_, INVERSE>([at(8), at(11), at(2), at(5)]);
    let column = |j: usize| three::<_, INVERSE>(a[j], b[j], c[j]);
    let [a, b, c, d] = [column(0), column(1), column(2), column(3)];
    [
        a[0], b[1], c[2], d[0], a[1], b[2], c[0], d[1], a[2], b[0], c[1], d[2],
    ]
}

#[inline(always)]
fn five<V: MixedValue<Scalar: FftRoots<N>>, const N: usize, const INVERSE: bool>(
    [a, b, c, d, e]: [V; 5],
) -> [V; 5] {
    let w1 = scalar_twiddle::<N, true, V::Scalar>(N / 5);
    let w2 = scalar_twiddle::<N, true, V::Scalar>(2 * (N / 5));
    let (s1, s2) = (b.add(e), c.add(d));
    let (d1, d2) = (b.sub(e), c.sub(d));
    // Bins k and 5-k share the cosine sum and have opposite sine terms.
    let cosine = |p, q| s2.mul_add(q, s1.mul_add(p, a));
    let sine = |p, q| d2.mul_add(q, d1.scaled(p)).turn::<INVERSE>();
    let (c1, c2) = (cosine(w1.re, w2.re), cosine(w2.re, w1.re));
    let (s1_rot, s2_rot) = (sine(w1.im, w2.im), sine(w2.im, -w1.im));
    [
        a.add(s1).add(s2),
        c1.add(s1_rot),
        c2.add(s2_rot),
        c2.sub(s2_rot),
        c1.sub(s1_rot),
    ]
}

// Two shared radix-5 passes. The first frequency is the low base-5
// digit of the final bin. Only the inner 4 by 4 block needs twiddles.
#[inline(always)]
fn twenty_five<V: MixedValue<Scalar: FftRoots<N>>, const N: usize, const INVERSE: bool>(
    at: impl Fn(usize) -> V,
) -> [V; 25] {
    let columns: [_; 5] = unrolled(|j| five::<_, N, INVERSE>(unrolled(|i| at(5 * i + j))));
    let rows: [_; 5] = unrolled(|k| {
        five::<_, N, INVERSE>(unrolled(|j| {
            let x = columns[j][k];
            if j * k == 0 {
                x
            } else {
                x.mul_root(scalar_twiddle::<N, INVERSE, V::Scalar>(j * k * (N / 25)))
            }
        }))
    });
    unrolled(|k| rows[k % 5][k / 5])
}

// Good-Thomas with n = 5a + 2b (mod 10). Bin k uses (k mod 2, k mod 5).
#[inline(always)]
fn ten<V: MixedValue<Scalar: FftRoots<N>>, const N: usize, const INVERSE: bool>(
    at: impl Fn(usize) -> V,
) -> [V; 10] {
    let [a, b, c, d, e] = [at(0), at(2), at(4), at(6), at(8)];
    let [f, g, h, i, j] = [at(5), at(7), at(9), at(1), at(3)];
    let even = five::<_, N, INVERSE>([a.add(f), b.add(g), c.add(h), d.add(i), e.add(j)]);
    let odd = five::<_, N, INVERSE>([a.sub(f), b.sub(g), c.sub(h), d.sub(i), e.sub(j)]);
    [
        even[0], odd[1], even[2], odd[3], even[4], odd[0], even[1], odd[2], even[3], odd[4],
    ]
}

// Odd DFTs share sums and differences of opposite samples. The two
// outputs of each pair differ only by the sign of the rotated sine sum.
#[inline(always)]
fn odd<
    V: MixedValue<Scalar: FftRoots<N>>,
    const N: usize,
    const INVERSE: bool,
    const LEN: usize,
    const PAIRS: usize,
>(
    at: impl Fn(usize) -> V,
) -> [V; LEN] {
    const { assert!(LEN == 2 * PAIRS + 1) }
    let x0 = at(0);
    let sums: [_; PAIRS] = unrolled(|i| at(i + 1).add(at(LEN - i - 1)));
    let diffs: [_; PAIRS] = unrolled(|i| at(i + 1).sub(at(LEN - i - 1)));
    let dc = sums.into_iter().fold(x0, V::add);
    let bins: [_; PAIRS] = unrolled(
        #[inline(always)]
        |i| {
            let roots: [_; PAIRS] =
                unrolled(|j| scalar_twiddle::<N, true, V::Scalar>((j + 1) * (i + 1) * (N / LEN)));
            odd_pair::<_, INVERSE, PAIRS>(x0, &sums, &diffs, &roots)
        },
    );
    unrolled(|k| match k {
        0 => dc,
        k if k <= PAIRS => bins[k - 1][0],
        _ => bins[LEN - 1 - k][1],
    })
}

#[inline(always)]
fn odd_pair<V: MixedValue, const INVERSE: bool, const PAIRS: usize>(
    x0: V,
    sums: &[V; PAIRS],
    diffs: &[V; PAIRS],
    roots: &[Complex<V::Scalar>; PAIRS],
) -> [V; 2] {
    let mut even = x0;
    for j in 0..PAIRS {
        even = sums[j].mul_add(roots[j].re, even);
    }
    let mut odd = diffs[0].scaled(roots[0].im);
    for j in 1..PAIRS {
        odd = diffs[j].mul_add(roots[j].im, odd);
    }
    let odd = odd.turn::<INVERSE>();
    [even.add(odd), even.sub(odd)]
}

// Resolve the concrete array type before monomorphization. The closure
// reads exactly LEN rows and LLVM can inline the selected butterfly.
#[inline(always)]
pub(super) fn butterfly<
    V: MixedValue<Scalar: FftRoots<N>>,
    const N: usize,
    const INVERSE: bool,
    const LEN: usize,
    F: Fn(usize) -> V,
>(
    read: F,
) -> [V; LEN] {
    macro_rules! select {
        ($at:ident, $($size:literal => $bins:expr),+ $(,)?) => {
            const {
                let kernel: fn(F) -> [V; LEN] = match LEN {
                    $($size => |$at: F| {
                        let bins: [V; $size] = $bins;
                        *bins.first_chunk::<LEN>().unwrap()
                    },)+
                    _ => unreachable!(),
                };
                kernel
            }
        };
    }
    let kernel = butterflies!(select, at);
    kernel(read)
}

// Keep each set of columns in its own frame in unoptimized builds.
#[cfg_attr(debug_assertions, inline)]
#[cfg_attr(not(debug_assertions), inline(always))]
fn columns<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const HEIGHT: usize,
    const GROUPS: usize,
>(
    input: &[Complex<T>; N],
    width: usize,
    start: usize,
) -> [[Row<T>; 4]; GROUPS] {
    let bins = butterfly::<_, N, INVERSE, HEIGHT, _>(|i| load(input, i * width + start));
    unrolled(
        #[inline(always)]
        |group| {
            let base = 4 * group;
            // Padding repeats the last live bin and is discarded at the final store.
            let rows = unrolled(|lane| {
                let i = (base + lane).min(HEIGHT - 1);
                bins[i].twiddle::<N, INVERSE>(i, start).0
            });
            Row::transpose(rows)
        },
    )
}

#[cfg_attr(not(debug_assertions), inline(always))]
pub(super) fn apply<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const RADER_INNER: bool,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    #[cfg(all(
        feature = "planner-audit-strip",
        any(target_arch = "aarch64", target_arch = "x86_64")
    ))]
    if !RADER_INNER {
        macro_rules! strip_width {
            ($at:ident, $($w:literal => $bins:expr),+ $(,)?) => {
                const {
                    let run: Option<fn(&[Complex<T>; N], &mut [Complex<T>; N]) -> bool> =
                        match strip_width(N, T::Simd::LANES) {
                            $(Some($w) => Some(T::try_strip::<INVERSE, $w>),)+
                            _ => None,
                        };
                    run
                }
            };
        }
        if let Some(run) = butterflies!(strip_width, at) {
            if run(input, output) {
                return;
            }
        }
    }
    macro_rules! select_height {
        ($at:ident, $($h:literal => $bins:expr),+ $(,)?) => {
            const {
                let kernel: fn(&[Complex<T>; N], &mut [Complex<T>; N]) = match plan_radix(N, T::Simd::LANES, RADER_INNER) {
                    $(Some($h) => plan::<T, N, INVERSE, RADER_INNER, $h, { ($h as usize).div_ceil(4) }>,)+
                    _ => |_, _| unreachable!(),
                };
                kernel
            }
        };
    }
    let kernel = const {
        let default = butterflies!(select_height, at);
        #[cfg(any(target_arch = "x86_64", feature = "planner-audit-short"))]
        let default = if RADER_INNER {
            default
        } else {
            match short_first::select::<T, N, INVERSE>() {
                Some(schedule) => schedule,
                None => default,
            }
        };
        default
    };
    kernel(input, output)
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn plan<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const RADER_INNER: bool,
    const HEIGHT: usize,
    const GROUPS: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    #[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
    {
        // Resolve both array dimensions before instantiating the tiled passes.
        macro_rules! select_tiles {
            ($at:ident, $($w:literal => $bins:expr),+ $(,)?) => {
                const {
                    let kernel: fn(&[Complex<T>; N], &mut [Complex<T>; N]) -> bool = match N / HEIGHT {
                        $($w => T::try_tiles::<INVERSE, HEIGHT, $w>,)+
                        _ => unreachable!(),
                    };
                    kernel
                }
            };
        }
        let try_tiles = butterflies!(select_tiles, at);
        let force_columns = !RADER_INNER
            && cfg!(any(
                feature = "planner-audit-four",
                feature = "planner-audit-single"
            ));
        if !force_columns && try_tiles(input, output) {
            return;
        }
    }
    macro_rules! select_width {
        ($at:ident, $($w:literal => $bins:expr),+ $(,)?) => {
            const {
                let kernel: fn(&[Complex<T>; N], &mut [Complex<T>; N]) = match N / HEIGHT {
                    $($w => if single::preferred(N, T::Simd::LANES, RADER_INNER) {
                        if RADER_INNER && single::unroll_stores(N, T::Simd::LANES) {
                            single::apply::<T, N, INVERSE, HEIGHT, $w, true>
                        } else {
                            single::apply::<T, N, INVERSE, HEIGHT, $w, false>
                        }
                    } else {
                        compose::<T, N, INVERSE, HEIGHT, $w, GROUPS, { ($w as usize).div_ceil(4) }>
                    },)+
                    _ => unreachable!(),
                };
                kernel
            }
        };
    }
    let kernel = butterflies!(select_width, at);
    kernel(input, output)
}

// The last tile ends on the right edge. Overlapping columns are read
// from the earlier tile, so loads and the transpose never need a tail loop.
struct Columns<'a, T, const WIDTH: usize, const GROUPS: usize> {
    tiles: &'a [[[Row<T>; 4]; GROUPS]],
    group: usize,
}

impl<T: Copy, const WIDTH: usize, const GROUPS: usize> Columns<'_, T, WIDTH, GROUPS> {
    #[inline(always)]
    fn start(tile: usize) -> usize {
        (4 * tile).min(WIDTH - 4)
    }

    #[inline(always)]
    fn get(&self, i: usize) -> Row<T> {
        let tile = i / 4;
        self.tiles[tile][self.group][i - Self::start(tile)]
    }
}

const fn use_coprime(height: usize, width: usize, lanes: usize) -> bool {
    // With two or three rows and a coprime width, Good-Thomas replaces all the
    // twiddle products with permutations. Input n = WIDTH*a + HEIGHT*b mod N.
    // With the AVX backend and AVX-512 enabled, LLVM turns the strided
    // input permutation into expensive masked loads. Keep contiguous
    // columns on that target.
    let masked_loads = cfg!(all(
        not(feature = "simd-audit-sse2"),
        target_feature = "avx512f"
    ));
    // For two rows, the permutation won on NEON only when a vector
    // holds one complex sample. Wider vectors favor contiguous loads.
    let prefer_permutation = match height {
        2 => lanes == 2,
        3 => !masked_loads,
        _ => false,
    };
    prefer_permutation && !width.is_multiple_of(height)
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn compose<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const HEIGHT: usize,
    const WIDTH: usize,
    const GROUPS: usize,
    const TILES: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let finish = |columns: Columns<'_, T, WIDTH, GROUPS>| {
        butterfly::<_, N, INVERSE, WIDTH, _>(|i| columns.get(i))
    };
    const { assert!(WIDTH >= 4 && WIDTH <= 31) }
    let tiles: [_; TILES] = unrolled(
        #[inline(always)]
        |i| {
            let start = Columns::<T, WIDTH, GROUPS>::start(i);
            if const { use_coprime(HEIGHT, WIDTH, T::Simd::LANES) } {
                let row =
                    |a: usize| Row(from_fn(|b| input[(WIDTH * a + HEIGHT * (start + b)) % N]));
                let bins = butterfly::<_, N, INVERSE, HEIGHT, _>(row);
                let rows = unrolled(|i| bins[i.min(HEIGHT - 1)].0);
                [Row::transpose(rows); GROUPS]
            } else {
                columns::<_, N, INVERSE, HEIGHT, GROUPS>(input, WIDTH, start)
            }
        },
    );
    if const { use_coprime(HEIGHT, WIDTH, T::Simd::LANES) } {
        // Output k comes from column k mod WIDTH and lane k mod HEIGHT.
        let bins = finish(Columns {
            tiles: &tiles,
            group: 0,
        });
        let groups: [[_; HEIGHT]; WIDTH] =
            unrolled(|i| from_fn(|lane| bins[(HEIGHT * i + lane) % WIDTH].0[lane]));
        *output = *groups.as_flattened().first_chunk::<N>().unwrap();
        return;
    }
    *output = collect::<_, N, HEIGHT, WIDTH, GROUPS>(unrolled(
        #[inline(always)]
        |group| {
            finish(Columns {
                tiles: &tiles,
                group,
            })
        },
    ))
}

#[inline(always)]
fn collect<
    T: Copy,
    const N: usize,
    const HEIGHT: usize,
    const WIDTH: usize,
    const GROUPS: usize,
>(
    groups: [[Row<T>; WIDTH]; GROUPS],
) -> [Complex<T>; N] {
    // The transpose kept one independent output bin per lane. Only
    // emit the live lanes, interleaved in natural frequency order.
    let rows: [[_; HEIGHT]; WIDTH] = unrolled(
        #[inline(always)]
        |i| unrolled(|j| groups[j / 4][i].0[j % 4]),
    );
    *rows.as_flattened().first_chunk::<N>().unwrap()
}

// Expose constant twiddle and tile indices to LLVM in optimized builds.
// Keep debug builds small and evaluate each element exactly once.
#[inline(always)]
pub(super) fn unrolled<T: Copy, const K: usize>(mut f: impl FnMut(usize) -> T) -> [T; K] {
    const { assert!(K > 0 && K <= 31) }
    if cfg!(debug_assertions) {
        return from_fn(f);
    }
    let mut out = [f(0); K];
    macro_rules! fill {
        ($($i:literal),*) => { $(if K > $i { out[$i] = f($i); })* };
    }
    fill!(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19);
    fill!(20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30);
    out
}

#[test]
fn unrolled_visits_each_index_once_in_order() {
    let mut next = 0;
    let values: [usize; 31] = unrolled(|i| {
        assert_eq!(i, next);
        next += 1;
        i
    });
    assert_eq!(values, from_fn(|i| i));
    assert_eq!(next, values.len());
    assert_eq!(unrolled(|i| i), [0]);
}

#[test]
fn every_compatible_pair_has_a_plan() {
    for &h in RADICES {
        for &w in RADICES {
            let n = h * w;
            if w < 4 || n > crate::MAX_LEN {
                continue;
            }
            let selected = radix(n).unwrap();
            assert!(RADICES.contains(&selected) && RADICES.contains(&(n / selected)));
            assert!(n.is_multiple_of(selected) && n / selected >= 4);
        }
    }
}

#[test]
fn measured_plans_only_change_standalone_factors() {
    // (length, f32 height, f64 height), with zero keeping the tile estimate.
    let preferences: &[(usize, usize, usize)] = if cfg!(target_arch = "aarch64") {
        &[(18, 0, 2), (24, 0, 3), (42, 2, 3)]
    } else if cfg!(all(
        target_arch = "x86_64",
        any(feature = "simd-audit-sse2", not(target_feature = "avx"))
    )) {
        &[
            (24, 2, 2),
            (30, 2, 0),
            (36, 2, 3),
            (42, 2, 2),
            (48, 2, 2),
            (54, 3, 0),
        ]
    } else {
        &[]
    };
    for n in 1..=crate::MAX_LEN {
        let (_, single, double) = preferences
            .iter()
            .copied()
            .find(|p| p.0 == n)
            .unwrap_or_default();
        for (lanes, height) in [
            (<f32 as FftScalar>::Simd::LANES, single),
            (<f64 as FftScalar>::Simd::LANES, double),
        ] {
            let original = scheduled_radix(n, lanes);
            assert_eq!(plan_radix(n, lanes, true), original);
            let expected = if height == 0 { original } else { Some(height) };
            assert_eq!(
                plan_radix(n, lanes, false),
                expected,
                "n={n}, lanes={lanes}"
            );
        }
    }
}

#[test]
fn scheduled_factors_preserve_support() {
    for n in 1..=crate::MAX_LEN {
        for lanes in [
            <f32 as FftScalar>::Simd::LANES,
            <f64 as FftScalar>::Simd::LANES,
        ] {
            let chosen = scheduled_radix(n, lanes);
            assert_eq!(chosen.is_some(), supports(n));
            if let Some(h) = chosen {
                assert!(n.is_multiple_of(h) && n / h >= 4);
                assert!(RADICES.contains(&h) && RADICES.contains(&(n / h)));
            }
        }
    }
}

#[cfg(any(target_arch = "aarch64", target_arch = "x86_64"))]
#[test]
fn native_factors_avoid_excess_overlap() {
    let lanes = <f32 as FftScalar>::Simd::LANES;
    assert_eq!(radix(54), Some(3));
    assert_eq!(scheduled_radix(54, lanes), Some(6));
    assert_eq!(scheduled_radix(30, lanes), radix(30));
    assert_eq!(
        scheduled_radix(30, <f64 as FftScalar>::Simd::LANES),
        radix(30)
    );
    assert_eq!(scheduled_radix(27, lanes), radix(27));
}

#[cfg(target_arch = "x86_64")]
#[test]
fn overlapping_tiles_respect_first_pass_pressure() {
    let single = <f32 as FftScalar>::Simd::LANES;
    let double = <f64 as FftScalar>::Simd::LANES;
    for n in [56, 72, 84] {
        assert_eq!(scheduled_radix(n, single), Some(4));
    }
    assert_eq!(scheduled_radix(96, single), Some(8));
    if double == 2 {
        assert_eq!(scheduled_radix(56, double), Some(7));
    } else {
        assert_eq!(scheduled_radix(56, double), Some(4));
        assert_eq!(scheduled_radix(84, double), Some(4));
    }
}

#[cfg(all(test, target_arch = "x86_64"))]
const _: () = {
    let single = <f32 as FftScalar>::Simd::LANES;
    let double = <f64 as FftScalar>::Simd::LANES;
    assert!(matches!(scheduled_radix(18, single), Some(2)));
    assert!(matches!(scheduled_radix(18, double), Some(h) if h == if double == 2 { 3 } else { 2 }));
    assert!(matches!(scheduled_radix(12, single), Some(3)));
    assert!(matches!(scheduled_radix(54, single), Some(6)));
};

#[test]
fn radix25_catalogue_scope() {
    for n in [50, 75, 100, 150, 200] {
        for lanes in [2, 4, 8] {
            let h = scheduled_radix(n, lanes).unwrap();
            assert!(h != 25 && n / h != 25);
        }
    }
    for n in [125, 175] {
        assert!(supports(n));
    }
}
