//! Standalone AVX interleaved schedule with the short input group first.
use super::*;

// Only the live prefix of each Row reaches the transpose or final store.
const TILE: usize = if cfg!(feature = "planner-audit-two") {
    2
} else {
    4
};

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
            if RADICES[j] == w {
                return Some(h);
            }
            j += 1;
        }
    }
    None
}

// Resolve both dimensions in const evaluation. Only the selected pair
// reaches the runtime kernel, even in a build using just one length.
pub(super) const fn select<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
) -> Option<Kernel<T, N>> {
    macro_rules! select_height {
        ($at:ident, $($h:literal => $bins:expr),+ $(,)?) => {
            match height(N) {
                $(Some($h) => Some(select_width::<T, N, INVERSE, $h, { ($h as usize).div_ceil(TILE) }>()),)+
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
                $($w => {
                    if cfg!(feature = "planner-audit-reverse") {
                        single::apply::<T, N, INVERSE, $w, H, true>
                    } else if cfg!(feature = "planner-audit-single") {
                        single::apply::<T, N, INVERSE, H, $w, true>
                    } else {
                        apply::<T, N, INVERSE, H, $w, { ($w as usize).div_ceil(TILE) }, GROUPS>
                    }
                },)+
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
        let chosen = height(n);
        assert_eq!(chosen.is_some(), super::supports(n), "{n}");
        if let Some(h) = chosen {
            count += usize::from(!n.is_power_of_two());
            let w = n / h;
            assert!(h <= w && w >= 4 && h * w == n);
            assert!(RADICES.contains(&h) && RADICES.contains(&w));
        }
    }
    assert_eq!(count, 117);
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
        assert!(TILES == W.div_ceil(TILE) && GROUPS == H.div_ceil(TILE));
    }
    let head = (W - 1) % TILE + 1;
    let tiles: [[Row<T>; H]; TILES] = unrolled(
        #[inline(always)]
        |tile| {
            let (start, count) = if tile == 0 {
                (0, head)
            } else {
                (head + TILE * (tile - 1), TILE)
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
            let start = TILE * group;
            let count = (H - start).min(TILE);
            let rows: [_; W] = unrolled(
                #[inline(always)]
                |c| {
                    let (tile, lane) = if c < head {
                        (0, c)
                    } else {
                        (1 + (c - head) / TILE, (c - head) % TILE)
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
