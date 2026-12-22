//! Power-of-two transforms with radix-4 and radix-2 stages.
use super::Split;
use crate::{scalar_twiddle, FftRoots, FftScalar, SimdBackend};

pub(crate) struct Radix2Butterfly<const N: usize, const INVERSE: bool>;

// Stage-sized twiddles in the order consumed by SIMD lanes.
// The active stage length is const, so the strided root gather is performed
// while evaluating these constants rather than inside every butterfly batch.
struct StageTwiddles<T, const N: usize, const LEN: usize>(core::marker::PhantomData<T>);

impl<T: FftRoots<N>, const N: usize, const LEN: usize> StageTwiddles<T, N, LEN> {
    const TW1_RE: [T; LEN] = Self::gather(&T::ROOT_RE, 1);
    const TW1_IM: [T; LEN] = Self::gather(&T::ROOT_IM, 1);
    const TW2_RE: [T; LEN] = Self::gather(&T::ROOT_RE, 2);
    const TW2_IM: [T; LEN] = Self::gather(&T::ROOT_IM, 2);
    const TW3_RE: [T; LEN] = Self::gather(&T::ROOT_RE, 3);
    const TW3_IM: [T; LEN] = Self::gather(&T::ROOT_IM, 3);

    const fn gather(roots: &[T; N], power: usize) -> [T; LEN] {
        // Radix 2 needs the first power across half the stage. Radix 4
        // uses all three powers across the first quarter.
        let count = if power == 1 { LEN / 2 } else { LEN / 4 };
        let root_scale = N / LEN;
        let mut values = [roots[0]; LEN];
        let mut q = 0;
        while q < count {
            values[q] = roots[(power * q * root_scale) % N];
            q += 1;
        }
        values
    }
}

macro_rules! radix2_stage {
    ($output:ident, $len:expr) => {
        if N >= $len {
            let mut base = 0;
            while base < N {
                Self::stage::<T, T::Simd, $len>(&mut $output, base);
                base += $len;
            }
        }
    };
}

macro_rules! radix4_butterfly {
    ($output:ident, $base:ident, $len:tt, $j:expr) => {
        if $j < $len / 4 {
            let i0 = $base + $j;
            let i1 = i0 + $len / 4;
            let i2 = i1 + $len / 4;
            let i3 = i2 + $len / 4;
            let x0r = $output.re[i0];
            let x0i = $output.im[i0];
            // The first radix-4 stage has only q=0. Multiplying by 1+0i
            // can otherwise leave six scalar libm calls per butterfly.
            let load = |i: usize, power: usize| {
                let re = $output.re[i];
                let im = $output.im[i];
                if cfg!(feature = "planner-audit-8192-unity")
                    && crate::planner::audit_power(N)
                    && $len == 4
                {
                    (re, im)
                } else {
                    let tw = scalar_twiddle::<N, INVERSE, T>(power * $j * (N / $len));
                    (
                        re.mul_add(tw.re, -im * tw.im),
                        im.mul_add(tw.re, re * tw.im),
                    )
                }
            };
            let (x1r, x1i) = load(i1, 1);
            let (x2r, x2i) = load(i2, 2);
            let (x3r, x3i) = load(i3, 3);

            let e0r = x0r + x2r;
            let e0i = x0i + x2i;
            let e1r = x0r - x2r;
            let e1i = x0i - x2i;
            let s1r = x1r + x3r;
            let s1i = x1i + x3i;
            let d1r = x1r - x3r;
            let d1i = x1i - x3i;
            let (o1r, o1i) = if INVERSE { (-d1i, d1r) } else { (d1i, -d1r) };

            $output.re[i0] = e0r + s1r;
            $output.im[i0] = e0i + s1i;
            $output.re[i1] = e1r + o1r;
            $output.im[i1] = e1i + o1i;
            $output.re[i2] = e0r - s1r;
            $output.im[i2] = e0i - s1i;
            $output.re[i3] = e1r - o1r;
            $output.im[i3] = e1i - o1i;
        }
    };
}

macro_rules! radix4_stage {
    ($output:ident, $len:tt) => {
        if N >= $len {
            let mut base = 0;
            while base < N {
                let lanes = <T as FftScalar>::Simd::LANES;
                let mut q = 0;
                while q + lanes <= $len / 4 {
                    Self::stage4::<T, T::Simd, $len>(&mut $output, base, q);
                    q += lanes;
                }
                #[cfg(all(
                    target_arch = "x86_64",
                    target_feature = "avx",
                    not(feature = "simd-audit-sse2")
                ))]
                if q < $len / 4 {
                    q = Self::stage4_tail::<T, _, $len>(&mut $output, base, q, T::Simd::narrow());
                }
                while q < $len / 4 {
                    radix4_butterfly!($output, base, $len, q);
                    q += 1;
                }
                base += $len;
            }
        }
    };
}

impl<const N: usize, const INVERSE: bool> Radix2Butterfly<N, INVERSE> {
    const BITS: usize = {
        let mut bits = 0;
        while (1usize << bits) < N {
            bits += 1;
        }
        bits
    };

    const DEEP_RADIX4: bool =
        cfg!(feature = "planner-audit-8192-radix4") && crate::planner::audit_power(N);

    const DIGIT_REVERSED: [usize; N] = {
        let bits = Self::BITS;
        let mut widths = [0; usize::BITS as usize];
        let mut groups = 0;
        let mut remaining = bits;
        while remaining > 0 {
            if (groups < 2 || Self::DEEP_RADIX4) && remaining >= 2 {
                widths[groups] = 2;
                remaining -= 2;
            } else {
                widths[groups] = 1;
                remaining -= 1;
            }
            groups += 1;
        }

        let mut shifts = [0; usize::BITS as usize];
        let mut shift = 0;
        let mut group = 0;
        while group < groups {
            shifts[group] = shift;
            shift += widths[group];
            group += 1;
        }

        let mut indices = [0; N];
        let mut i = 0;
        while i < N {
            let mut reversed = 0;
            let mut destination_shift = 0;
            let mut group = groups;
            while group > 0 {
                group -= 1;
                let width = widths[group];
                let mask = (1 << width) - 1;
                let digit = (i >> shifts[group]) & mask;
                reversed |= digit << destination_shift;
                destination_shift += width;
            }
            indices[i] = reversed;
            i += 1;
        }
        indices
    };

    // Use full vectors first, then a narrower vector if one fits. For
    // example, a 16-point radix-4 stage has just four independent lanes.
    #[cfg(all(
        target_arch = "x86_64",
        target_feature = "avx",
        not(feature = "simd-audit-sse2")
    ))]
    #[inline(always)]
    fn stage4_tail<T: FftRoots<N>, B: SimdBackend<T>, const LEN: usize>(
        output: &mut Split<T, N>,
        base: usize,
        mut q: usize,
        _: core::marker::PhantomData<B>,
    ) -> usize {
        const { assert!(B::LANES > 0) };
        while B::LANES <= LEN / 4 - q {
            Self::stage4::<T, B, LEN>(output, base, q);
            q += B::LANES;
        }
        q
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn stage4<T: FftRoots<N>, B: SimdBackend<T>, const LEN: usize>(
        output: &mut Split<T, N>,
        base: usize,
        q: usize,
    ) {
        let quarter = LEN / 4;
        let zero = B::splat(T::zero());
        // SAFETY: q + lanes <= LEN / 4 and each stage table has at least
        // LEN / 4 initialized entries.
        let (w1r, raw_w1i, w2r, raw_w2i, w3r, raw_w3i) = unsafe {
            (
                B::load(StageTwiddles::<T, N, LEN>::TW1_RE.as_ptr().add(q)),
                B::load(StageTwiddles::<T, N, LEN>::TW1_IM.as_ptr().add(q)),
                B::load(StageTwiddles::<T, N, LEN>::TW2_RE.as_ptr().add(q)),
                B::load(StageTwiddles::<T, N, LEN>::TW2_IM.as_ptr().add(q)),
                B::load(StageTwiddles::<T, N, LEN>::TW3_RE.as_ptr().add(q)),
                B::load(StageTwiddles::<T, N, LEN>::TW3_IM.as_ptr().add(q)),
            )
        };
        let (w1i, w2i, w3i) = if INVERSE {
            (raw_w1i, raw_w2i, raw_w3i)
        } else {
            (
                B::sub(zero, raw_w1i),
                B::sub(zero, raw_w2i),
                B::sub(zero, raw_w3i),
            )
        };

        let re = output.re.as_mut_ptr();
        let im = output.im.as_mut_ptr();
        let i0 = base + q;
        let i1 = i0 + quarter;
        let i2 = i1 + quarter;
        let i3 = i2 + quarter;
        // SAFETY: q + lanes <= quarter keeps all four vectors within the stage.
        unsafe {
            let x0r = B::load(re.add(i0));
            let x0i = B::load(im.add(i0));
            let x1r = B::mul_add(
                B::load(re.add(i1)),
                w1r,
                B::mul(B::load(im.add(i1)), B::sub(zero, w1i)),
            );
            let x1i = B::mul_add(B::load(im.add(i1)), w1r, B::mul(B::load(re.add(i1)), w1i));
            let x2r = B::mul_add(
                B::load(re.add(i2)),
                w2r,
                B::mul(B::load(im.add(i2)), B::sub(zero, w2i)),
            );
            let x2i = B::mul_add(B::load(im.add(i2)), w2r, B::mul(B::load(re.add(i2)), w2i));
            let x3r = B::mul_add(
                B::load(re.add(i3)),
                w3r,
                B::mul(B::load(im.add(i3)), B::sub(zero, w3i)),
            );
            let x3i = B::mul_add(B::load(im.add(i3)), w3r, B::mul(B::load(re.add(i3)), w3i));

            let e0r = B::add(x0r, x2r);
            let e0i = B::add(x0i, x2i);
            let e1r = B::sub(x0r, x2r);
            let e1i = B::sub(x0i, x2i);
            let s1r = B::add(x1r, x3r);
            let s1i = B::add(x1i, x3i);
            let d1r = B::sub(x1r, x3r);
            let d1i = B::sub(x1i, x3i);
            let (o1r, o1i) = if INVERSE {
                (B::sub(zero, d1i), d1r)
            } else {
                (d1i, B::sub(zero, d1r))
            };

            B::store(re.add(i0), B::add(e0r, s1r));
            B::store(im.add(i0), B::add(e0i, s1i));
            B::store(re.add(i1), B::add(e1r, o1r));
            B::store(im.add(i1), B::add(e1i, o1i));
            B::store(re.add(i2), B::sub(e0r, s1r));
            B::store(im.add(i2), B::sub(e0i, s1i));
            B::store(re.add(i3), B::sub(e1r, o1r));
            B::store(im.add(i3), B::sub(e1i, o1i));
        }
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn stage<T: FftRoots<N>, B: SimdBackend<T>, const LEN: usize>(
        output: &mut Split<T, N>,
        base: usize,
    ) {
        let half = LEN / 2;
        let root_scale = N / LEN;
        let lanes = B::LANES;
        let mut j = 0;
        while j + lanes <= half {
            let zero = B::splat(T::zero());
            // SAFETY: j + lanes <= half and the twiddle table initializes
            // LEN / 2 values for this radix-2 stage.
            let (wr, raw_wi) = unsafe {
                (
                    B::load(StageTwiddles::<T, N, LEN>::TW1_RE.as_ptr().add(j)),
                    B::load(StageTwiddles::<T, N, LEN>::TW1_IM.as_ptr().add(j)),
                )
            };
            let wi = if INVERSE {
                raw_wi
            } else {
                B::sub(zero, raw_wi)
            };
            let a = base + j;
            let b = a + half;
            let re = output.re.as_mut_ptr();
            let im = output.im.as_mut_ptr();

            // SAFETY: j + lanes <= half keeps both halves inside this stage's
            // block; both source halves and destination ranges are initialized.
            unsafe {
                let ar = B::load(re.add(a));
                let ai = B::load(im.add(a));
                let br = B::load(re.add(b));
                let bi = B::load(im.add(b));
                let tr = B::mul_add(br, wr, B::mul(bi, B::sub(zero, wi)));
                let ti = B::mul_add(bi, wr, B::mul(br, wi));
                B::store(re.add(a), B::add(ar, tr));
                B::store(im.add(a), B::add(ai, ti));
                B::store(re.add(b), B::sub(ar, tr));
                B::store(im.add(b), B::sub(ai, ti));
            }
            j += lanes;
        }

        while j < half {
            let a = base + j;
            let b = a + half;
            let tw = scalar_twiddle::<N, INVERSE, T>(j * root_scale);
            let tr = output.re[b].mul_add(tw.re, -output.im[b] * tw.im);
            let ti = output.im[b].mul_add(tw.re, output.re[b] * tw.im);
            let ar = output.re[a];
            let ai = output.im[a];
            output.re[a] = ar + tr;
            output.im[a] = ai + ti;
            output.re[b] = ar - tr;
            output.im[b] = ai - ti;
            j += 1;
        }
    }

    #[inline(always)]
    pub(crate) fn split<T: FftRoots<N>>(input: Split<T, N>) -> Split<T, N> {
        let zero = T::zero();
        let mut output = Split {
            re: [zero; N],
            im: [zero; N],
        };
        let mut i = 0;
        while i < N {
            let source = Self::DIGIT_REVERSED[i];
            output.re[i] = input.re[source];
            output.im[i] = input.im[source];
            i += 1;
        }

        Self::stages(output)
    }

    // Fuse complex-to-split conversion with the initial digit permutation.
    #[cfg(feature = "planner-audit-8192-gather")]
    #[inline(always)]
    pub(crate) fn gather<T: FftRoots<N>>(input: &[crate::Complex<T>; N]) -> Split<T, N> {
        let mut output = Split {
            re: [T::zero(); N],
            im: [T::zero(); N],
        };
        for (i, &source) in Self::DIGIT_REVERSED.iter().enumerate() {
            let x = input[source];
            output.re[i] = x.re;
            output.im[i] = x.im;
        }
        Self::stages(output)
    }

    #[inline(always)]
    fn stages<T: FftRoots<N>>(mut output: Split<T, N>) -> Split<T, N> {
        if Self::BITS == 1 {
            radix2_stage!(output, 2);
        } else if Self::BITS <= 3 {
            // Keep short plans in radix-4 form; deeper plans use radix-2
            // stages to limit the live values in each butterfly.
            radix4_stage!(output, 4);
            if Self::BITS % 2 == 1 {
                radix2_stage!(output, N);
            }
        } else {
            radix4_stage!(output, 4);
            radix4_stage!(output, 16);
            if Self::DEEP_RADIX4 {
                radix4_stage!(output, 64);
                radix4_stage!(output, 256);
                radix4_stage!(output, 1024);
                radix4_stage!(output, 4096);
                #[cfg(feature = "planner-audit-powers")]
                radix4_stage!(output, 16384);
            } else {
                radix2_stage!(output, 32);
                radix2_stage!(output, 64);
                radix2_stage!(output, 128);
                radix2_stage!(output, 256);
                #[cfg(feature = "planner-audit-8192")]
                {
                    radix2_stage!(output, 512);
                    radix2_stage!(output, 1024);
                    radix2_stage!(output, 2048);
                    radix2_stage!(output, 4096);
                }
            }
            #[cfg(feature = "planner-audit-8192")]
            if Self::DEEP_RADIX4 && Self::BITS % 2 == 1 {
                radix2_stage!(output, N);
            } else if !Self::DEEP_RADIX4 {
                radix2_stage!(output, 8192);
            }
        }
        output
    }
}

#[cfg(all(
    test,
    target_arch = "x86_64",
    not(feature = "simd-audit-sse2"),
    target_feature = "avx"
))]
mod avx_audit_tests {
    use super::{Radix2Butterfly, SimdBackend, Split};

    #[test]
    fn radix4_tail_consumes_only_complete_narrow_vectors() {
        // A 48-point stage has twelve columns. The first eight are already done.
        let mut data = Split {
            re: [0.0_f32; 48],
            im: [0.0; 48],
        };
        data.re[..12].fill(1.0);
        let end = Radix2Butterfly::<48, false>::stage4_tail::<f32, _, 48>(
            &mut data,
            0,
            8,
            crate::simd::F32::narrow(),
        );
        assert_eq!(end, 12);
        for row in data.re[12..].as_chunks::<12>().0 {
            assert_eq!(&row[..8], &[0.0; 8]);
            assert_eq!(&row[8..], &[1.0; 4]);
        }
        // Three remaining columns must be left to the scalar loop.
        assert_eq!(
            Radix2Butterfly::<48, false>::stage4_tail::<f32, _, 48>(
                &mut data,
                0,
                9,
                crate::simd::F32::narrow(),
            ),
            9
        );
    }
}
