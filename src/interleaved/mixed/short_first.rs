//! Experimental interleaved schedule with the short input group first.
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

// Hold the factor pairs fixed for the experiment. Resolve the function
// pointer in const evaluation so only the requested shape is instantiated.
pub(super) const fn select<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
) -> Option<Kernel<T, N>> {
    macro_rules! shapes {
        ($(($h:literal, $w:literal)),+) => {
            match N {
                $(n if n == $h * $w => Some(apply::<T, N, INVERSE, $h, $w,
                    { ($w as usize).div_ceil(4) }, { ($h as usize).div_ceil(4) }>),)+
                _ => None,
            }
        };
    }
    shapes!(
        (4, 6),
        (3, 9),
        (6, 6),
        (6, 8),
        (6, 9),
        (9, 9),
        (9, 12),
        (9, 15),
        (9, 18)
    )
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
