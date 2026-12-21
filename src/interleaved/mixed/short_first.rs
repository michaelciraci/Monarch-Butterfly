//! Standalone interleaved schedule with statically selected butterflies.
use super::*;

// Static dispatch by array length keeps the butterfly inline even for
// large transforms where LLVM outlines a function-pointer call.
trait Transform: Sized {
    type Scalar;
    fn transform<const N: usize, const INVERSE: bool>(self) -> Self
    where
        Self::Scalar: FftRoots<N>;
}

macro_rules! impl_transforms {
    ($at:ident, $($size:literal => $bins:expr),+ $(,)?) => {
        $(impl<T: FftScalar> Transform for [Row<T>; $size] {
            type Scalar = T;
            #[inline(always)]
            fn transform<const N: usize, const INVERSE: bool>(self) -> Self
            where T: FftRoots<N> {
                let $at = |i: usize| self[i];
                $bins
            }
        })+
    };
}
butterflies!(impl_transforms, at);

type Kernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N]);

// Choose the closest supported pair with the smaller butterfly first.
// The second pass requires at least four columns.
const fn height(n: usize) -> Option<usize> {
    let mut i = RADICES.len();
    while i > 0 {
        i -= 1;
        let h = RADICES[i];
        let w = n / h;
        if h > w || w < 4 || !n.is_multiple_of(h) {
            continue;
        }
        let mut j = i;
        while j < RADICES.len() {
            if RADICES[j] == w && allow_pair(h, w) {
                return Some(h);
            }
            j += 1;
        }
    }
    None
}

const AVX: bool = cfg!(all(
    target_arch = "x86_64",
    target_feature = "avx",
    not(feature = "simd-audit-sse2")
));

// Compare different factorizations in the same fully unrolled schedule.
// Prefer four live complex lanes per row in the first variant. The second
// puts the longer butterfly first where the second pass has enough columns.
pub(super) const fn selected_height(n: usize, lanes: usize) -> Option<usize> {
    if cfg!(feature = "planner-audit-rows") {
        match n {
            24 | 36 | 48 | 72 | 80 | 84 | 96 => return Some(4),
            88 | 112 | 120 | 144 | 192 => return Some(8),
            108 => return Some(6),
            54 => return Some(3),
            _ => {}
        }
    } else if cfg!(feature = "planner-audit-transpose") {
        match n {
            12 => return Some(2),
            36 | 54 => return Some(9),
            48 => return Some(8),
            72 | 96 | 108 => return Some(12),
            24 => return Some(6),
            80 | 120 => return Some(10),
            84 => return Some(12),
            88 => return Some(11),
            112 => return Some(14),
            144 | 192 => return Some(16),
            _ => {}
        }
    } else if AVX
        && !cfg!(any(
            feature = "planner-audit-legacy-schedule",
            feature = "planner-audit-short"
        ))
    {
        if let Some(h) = crate::planner::avx_height(n, lanes) {
            return Some(h);
        }
    }
    height(n)
}

// Resolve both dimensions in const evaluation. Only the selected pair
// reaches the runtime kernel, even in a build using just one length.
pub(super) const fn select<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
) -> Option<Kernel<T, N>> {
    if cfg!(any(
        feature = "planner-audit-generic",
        feature = "planner-audit-four",
        feature = "planner-audit-single"
    )) {
        return None;
    }
    if !AVX
        && !cfg!(feature = "planner-audit-short")
        && (cfg!(feature = "planner-audit-legacy-schedule")
            || !crate::planner::sse2_short(N, T::Simd::LANES))
    {
        return None;
    }
    if cfg!(feature = "planner-audit-rows") && N == 12 {
        return Some(super::super::direct::<T, N, INVERSE>);
    }
    macro_rules! select_height {
        ($at:ident, $($h:literal => $bins:expr),+ $(,)?) => {
            match selected_height(N, T::Simd::LANES) {
                $(Some($h) => Some(select_width::<T, N, INVERSE, $h, { ($h as usize).div_ceil(4) }>()),)+
                _ => None,
            }
        };
    }
    butterflies!(select_height, at)
}

const fn select_width<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const H: usize,
    const GROUPS: usize,
>() -> Kernel<T, N>
where
    [Row<T>; H]: Transform<Scalar = T>,
{
    macro_rules! select {
        ($at:ident, $($w:literal => $bins:expr),+ $(,)?) => {
            match N / H {
                $($w => apply::<T, N, INVERSE, H, $w, { ($w as usize).div_ceil(4) }, GROUPS>,)+
                _ => unreachable!(),
            }
        };
    }
    butterflies!(select, at)
}

#[test]
fn covers_every_mixed_shape() {
    let mut count = 0;
    for n in 1..=crate::MAX_LEN {
        for lanes in [2, 4, 8] {
            if let Some(h) = selected_height(n, lanes) {
                assert!(n.is_multiple_of(h) && n / h >= 4);
                assert!(has_butterfly(h) && has_butterfly(n / h));
            }
        }
        let chosen = height(n);
        assert_eq!(chosen.is_some(), super::supports(n), "{n}");
        if let Some(h) = chosen {
            count += usize::from(!n.is_power_of_two());
            let w = n / h;
            assert!(h <= w && w >= 4 && h * w == n);
            assert!(RADICES.contains(&h) && RADICES.contains(&w));
        }
    }
    assert_eq!(
        count,
        if cfg!(feature = "planner-audit-extended") {
            144
        } else {
            119
        }
    );
    for (h, w) in [
        (4, 6),
        (3, 9),
        (6, 6),
        (6, 8),
        (6, 9),
        (9, 9),
        (9, 12),
        (9, 15),
        (9, 18),
    ] {
        assert_eq!(height(h * w), Some(h));
    }
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn apply<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const H: usize,
    const W: usize,
    const TILES: usize,
    const GROUPS: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) where
    [Row<T>; H]: Transform<Scalar = T>,
    [Row<T>; W]: Transform<Scalar = T>,
{
    const {
        assert!(N == H * W && W >= 4);
        assert!(TILES == W.div_ceil(4) && GROUPS == H.div_ceil(4));
    }
    let head = (W - 1) % 4 + 1;
    let tiles: [[Row<T>; H]; TILES] = unrolled(
        #[inline(always)]
        |tile| {
            let (start, count) = if tile == 0 {
                (0, head)
            } else {
                (head + 4 * (tile - 1), 4)
            };
            let rows: [_; H] = unrolled(
                #[inline(always)]
                |r| Row(unrolled(|lane| input[r * W + start + lane.min(count - 1)])),
            );
            let bins = rows.transform::<N, INVERSE>();
            unrolled(
                #[inline(always)]
                |r| {
                    // A single leading column has only unity twiddles.
                    if count == 1 {
                        bins[r]
                    } else {
                        bins[r].twiddle::<N, INVERSE>(r, start)
                    }
                },
            )
        },
    );
    // Read transposed operands directly. Pad only the last output group
    // and store its live lanes before proceeding to the next group.
    unrolled::<(), GROUPS>(
        #[inline(always)]
        |group| {
            let start = 4 * group;
            let count = (H - start).min(4);
            let rows: [_; W] = unrolled(
                #[inline(always)]
                |c| {
                    let (tile, lane) = if c < head {
                        (0, c)
                    } else {
                        (1 + (c - head) / 4, (c - head) % 4)
                    };
                    Row(unrolled(|j| tiles[tile][start + j.min(count - 1)].0[lane]))
                },
            );
            let bins = rows.transform::<N, INVERSE>();
            unrolled::<(), W>(
                #[inline(always)]
                |r| {
                    let offset = r * H + start;
                    output[offset..offset + count].copy_from_slice(&bins[r].0[..count]);
                },
            );
        },
    );
}
