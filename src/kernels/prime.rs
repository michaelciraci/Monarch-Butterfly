//! Vectorized symmetric-pair transforms for large odd radices.
use super::{CooleyBuffer, CooleyTukey, Split};
use crate::{FftRoots, FftScalar, SimdBackend, MAX_FACTORS, MAX_ODD_HALF, MAX_SIMD_LANES};

// Large odd DFTs use the same symmetric-pair butterfly whether they appear as
// a standalone transform or as a Cooley-Tukey stage. Its roots are laid out by
// pair and then by adjacent output frequency so each SIMD batch can load them
// directly.
pub(crate) struct PrimeButterfly<T, const N: usize, const INVERSE: bool, const DEPTH: usize>(
    core::marker::PhantomData<T>,
);

// Smaller radices were slower with two batches on the measured host.
const MIN_BATCHED_PRIME_RADIX: usize = 53;

impl<T: FftRoots<N>, const N: usize, const INVERSE: bool, const DEPTH: usize>
    PrimeButterfly<T, N, INVERSE, DEPTH>
{
    const RADIX: usize = if DEPTH == MAX_FACTORS {
        N
    } else if CooleyTukey::<N, INVERSE>::FACTORIZATION.len > DEPTH {
        CooleyTukey::<N, INVERSE>::FACTORIZATION.factors[DEPTH]
    } else {
        1
    };

    // Recompute the final full vector from saved pairs, overwriting any
    // repeated bins with the same SIMD computation. A blocked table may
    // split this vector across two blocks, so keep its original tail.
    #[inline(always)]
    fn overlap_tail(half: usize, lanes: usize) -> bool {
        cfg!(feature = "planner-audit-prime-tail")
            && !cfg!(feature = "planner-audit-blocked")
            && core::mem::size_of::<T>() == core::mem::size_of::<f32>()
            && half >= lanes
            && !half.is_multiple_of(lanes)
    }

    // Store one two-vector frequency block for all input pairs contiguously.
    // The final partial block retains pair-major order with a shorter stride.
    const fn offset(pair: usize, k: usize) -> usize {
        let half = Self::RADIX / 2;
        if cfg!(feature = "planner-audit-blocked")
            && DEPTH == MAX_FACTORS
            && N >= MIN_BATCHED_PRIME_RADIX
        {
            let block = 2 * T::Simd::LANES;
            let start = k / block * block;
            let remaining = half - start;
            let stride = if remaining < block { remaining } else { block };
            start * half + pair * stride + (k - start)
        } else {
            pair * half + k
        }
    }

    const TWIDDLE_RE: [T; MAX_ODD_HALF * MAX_ODD_HALF] = Self::twiddles(&T::ROOT_RE);
    const TWIDDLE_IM: [T; MAX_ODD_HALF * MAX_ODD_HALF] = Self::twiddles(&T::ROOT_IM);

    const fn twiddles(roots: &[T; N]) -> [T; MAX_ODD_HALF * MAX_ODD_HALF] {
        let mut table = [roots[0]; MAX_ODD_HALF * MAX_ODD_HALF];
        if Self::RADIX > 1 {
            let root_scale = N / Self::RADIX;
            let half = Self::RADIX / 2;
            let mut pair = 0;
            while pair < half {
                let mut frequency = 0;
                while frequency < half {
                    let exponent = ((frequency + 1) * (pair + 1) * root_scale) % N;
                    table[Self::offset(pair, frequency)] = roots[exponent];
                    frequency += 1;
                }
                pair += 1;
            }
        }
        table
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    pub(super) fn combine_in_place<B: SimdBackend<T>>(
        buffer: &mut CooleyBuffer<T, N>,
        output_start: usize,
        radix: usize,
    ) {
        debug_assert_eq!(radix, Self::RADIX);
        debug_assert!(radix > 13 && radix % 2 == 1);
        const { assert!(B::LANES > 0 && B::LANES <= MAX_SIMD_LANES) };

        let lanes = B::LANES;
        let half = radix / 2;
        let zero = B::splat(T::zero());
        let mut pair_sums_re = [T::zero(); MAX_ODD_HALF];
        let mut pair_sums_im = [T::zero(); MAX_ODD_HALF];
        let mut pair_diffs_re = [T::zero(); MAX_ODD_HALF];
        let mut pair_diffs_im = [T::zero(); MAX_ODD_HALF];
        let x0_re = buffer.read_re(output_start);
        let x0_im = buffer.read_im(output_start);
        let mut dc_re = x0_re;
        let mut dc_im = x0_im;
        let mut pair = 0;
        while pair < half {
            let a = output_start + pair + 1;
            let b = output_start + radix - pair - 1;
            pair_sums_re[pair] = buffer.read_re(a) + buffer.read_re(b);
            pair_sums_im[pair] = buffer.read_im(a) + buffer.read_im(b);
            pair_diffs_re[pair] = buffer.read_re(a) - buffer.read_re(b);
            pair_diffs_im[pair] = buffer.read_im(a) - buffer.read_im(b);
            dc_re = dc_re + pair_sums_re[pair];
            dc_im = dc_im + pair_sums_im[pair];
            pair += 1;
        }
        buffer.write_re(output_start, dc_re);
        buffer.write_im(output_start, dc_im);

        // Take raw pointers after the DC write; the SIMD loops do not reborrow the buffer.
        let output_re = buffer.re.as_mut_ptr().cast::<T>();
        let output_im = buffer.im.as_mut_ptr().cast::<T>();

        let mut k = 0;
        while radix >= MIN_BATCHED_PRIME_RADIX && k + 2 * lanes <= half {
            let mut er0 = B::splat(x0_re);
            let mut ei0 = B::splat(x0_im);
            let mut or0 = zero;
            let mut oi0 = zero;
            let mut er1 = er0;
            let mut ei1 = ei0;
            let mut or1 = zero;
            let mut oi1 = zero;
            let mut pair = 0;
            while pair < half {
                // Both batches lie within the initialized row of twiddles.
                let (wr0, wi0, wr1, wi1) = unsafe {
                    let offset = pair * half + k;
                    (
                        B::load(Self::TWIDDLE_RE.as_ptr().add(offset)),
                        B::load(Self::TWIDDLE_IM.as_ptr().add(offset)),
                        B::load(Self::TWIDDLE_RE.as_ptr().add(offset + lanes)),
                        B::load(Self::TWIDDLE_IM.as_ptr().add(offset + lanes)),
                    )
                };
                let sr = B::splat(pair_sums_re[pair]);
                let si = B::splat(pair_sums_im[pair]);
                let dr = B::splat(pair_diffs_re[pair]);
                let di = B::splat(pair_diffs_im[pair]);
                er0 = B::mul_add(sr, wr0, er0);
                ei0 = B::mul_add(si, wr0, ei0);
                or0 = B::mul_add(dr, wi0, or0);
                oi0 = B::mul_add(di, wi0, oi0);
                er1 = B::mul_add(sr, wr1, er1);
                ei1 = B::mul_add(si, wr1, ei1);
                or1 = B::mul_add(dr, wi1, or1);
                oi1 = B::mul_add(di, wi1, oi1);
                pair += 1;
            }
            for (offset, er, ei, or, oi) in [(0, er0, ei0, or0, oi0), (lanes, er1, ei1, or1, oi1)] {
                let (odd_re, odd_im) = if INVERSE {
                    (B::sub(zero, oi), or)
                } else {
                    (oi, B::sub(zero, or))
                };
                let low = output_start + k + offset + 1;
                let high = output_start + radix - k - offset - lanes;
                // SAFETY: both low and high batches are within the output buffer.
                unsafe {
                    B::store(output_re.add(low), B::add(er, odd_re));
                    B::store(output_im.add(low), B::add(ei, odd_im));
                    B::store(output_re.add(high), B::reverse_lanes(B::sub(er, odd_re)));
                    B::store(output_im.add(high), B::reverse_lanes(B::sub(ei, odd_im)));
                }
            }
            k += 2 * lanes;
        }
        let overlap = Self::overlap_tail(half, lanes);
        while k + lanes <= half || (overlap && k < half) {
            if overlap {
                k = k.min(half - lanes);
            }
            let mut even_re = B::splat(x0_re);
            let mut even_im = B::splat(x0_im);
            let mut odd_re = zero;
            let mut odd_im = zero;
            let mut pair = 0;
            while pair < half {
                // SAFETY: k + lanes <= half, so this contiguous twiddle slice
                // is initialized in the const table.
                let (wr, wi) = unsafe {
                    (
                        B::load(Self::TWIDDLE_RE.as_ptr().add(pair * half + k)),
                        B::load(Self::TWIDDLE_IM.as_ptr().add(pair * half + k)),
                    )
                };
                even_re = B::mul_add(B::splat(pair_sums_re[pair]), wr, even_re);
                even_im = B::mul_add(B::splat(pair_sums_im[pair]), wr, even_im);
                odd_re = B::mul_add(B::splat(pair_diffs_re[pair]), wi, odd_re);
                odd_im = B::mul_add(B::splat(pair_diffs_im[pair]), wi, odd_im);
                pair += 1;
            }

            let (odd_out_re, odd_out_im) = if INVERSE {
                (B::sub(zero, odd_im), odd_re)
            } else {
                (odd_im, B::sub(zero, odd_re))
            };
            let low_start = output_start + k + 1;
            let high_start = output_start + radix - k - lanes;
            // SAFETY: low output frequencies are contiguous; reverse lanes
            // orders the paired high frequencies contiguously too.
            unsafe {
                B::store(output_re.add(low_start), B::add(even_re, odd_out_re));
                B::store(output_im.add(low_start), B::add(even_im, odd_out_im));
                B::store(
                    output_re.add(high_start),
                    B::reverse_lanes(B::sub(even_re, odd_out_re)),
                );
                B::store(
                    output_im.add(high_start),
                    B::reverse_lanes(B::sub(even_im, odd_out_im)),
                );
            }
            k += lanes;
        }

        while k < half {
            let mut even_re = x0_re;
            let mut even_im = x0_im;
            let mut odd_re = T::zero();
            let mut odd_im = T::zero();
            let mut pair = 0;
            while pair < half {
                let twiddle = pair * half + k;
                even_re = pair_sums_re[pair].mul_add(Self::TWIDDLE_RE[twiddle], even_re);
                even_im = pair_sums_im[pair].mul_add(Self::TWIDDLE_RE[twiddle], even_im);
                odd_re = pair_diffs_re[pair].mul_add(Self::TWIDDLE_IM[twiddle], odd_re);
                odd_im = pair_diffs_im[pair].mul_add(Self::TWIDDLE_IM[twiddle], odd_im);
                pair += 1;
            }
            let (odd_out_re, odd_out_im) = if INVERSE {
                (-odd_im, odd_re)
            } else {
                (odd_im, -odd_re)
            };
            let frequency = k + 1;
            buffer.write_re(output_start + frequency, even_re + odd_out_re);
            buffer.write_im(output_start + frequency, even_im + odd_out_im);
            buffer.write_re(output_start + radix - frequency, even_re - odd_out_re);
            buffer.write_im(output_start + radix - frequency, even_im - odd_out_im);
            k += 1;
        }
    }

    #[cfg_attr(debug_assertions, inline)]
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn combine_out_of_place<B: SimdBackend<T>>(
        scratch: &CooleyBuffer<T, N>,
        output: &mut CooleyBuffer<T, N>,
        output_start: usize,
        radix: usize,
    ) where
        T: FftScalar<Simd = B>,
    {
        debug_assert_eq!(radix, Self::RADIX);
        debug_assert!(radix > 13 && radix % 2 == 1);
        const { assert!(B::LANES > 0 && B::LANES <= MAX_SIMD_LANES) };

        let lanes = B::LANES;
        let half = radix / 2;
        let zero = B::splat(T::zero());
        let mut pair_sums_re = [T::zero(); MAX_ODD_HALF];
        let mut pair_sums_im = [T::zero(); MAX_ODD_HALF];
        let mut pair_diffs_re = [T::zero(); MAX_ODD_HALF];
        let mut pair_diffs_im = [T::zero(); MAX_ODD_HALF];
        let x0_re = scratch.read_re(output_start);
        let x0_im = scratch.read_im(output_start);
        let mut dc_re = x0_re;
        let mut dc_im = x0_im;
        let mut pair = 0;
        while pair < half {
            let a = output_start + pair + 1;
            let b = output_start + radix - pair - 1;
            pair_sums_re[pair] = scratch.read_re(a) + scratch.read_re(b);
            pair_sums_im[pair] = scratch.read_im(a) + scratch.read_im(b);
            pair_diffs_re[pair] = scratch.read_re(a) - scratch.read_re(b);
            pair_diffs_im[pair] = scratch.read_im(a) - scratch.read_im(b);
            dc_re = dc_re + pair_sums_re[pair];
            dc_im = dc_im + pair_sums_im[pair];
            pair += 1;
        }
        output.write_re(output_start, dc_re);
        output.write_im(output_start, dc_im);

        // Take raw pointers after the DC write; the SIMD loops do not reborrow the buffer.
        let output_re = output.re.as_mut_ptr().cast::<T>();
        let output_im = output.im.as_mut_ptr().cast::<T>();

        let mut k = 0;
        while N >= MIN_BATCHED_PRIME_RADIX && k + 2 * lanes <= half {
            let mut er0 = B::splat(x0_re);
            let mut ei0 = B::splat(x0_im);
            let mut or0 = zero;
            let mut oi0 = zero;
            let mut er1 = er0;
            let mut ei1 = ei0;
            let mut or1 = zero;
            let mut oi1 = zero;
            let mut pair = 0;
            while pair < half {
                // SAFETY: k advances by two vectors, so both loads stay
                // within one initialized coefficient block for this pair.
                let (wr0, wi0, wr1, wi1) = unsafe {
                    let offset = Self::offset(pair, k);
                    (
                        B::load(Self::TWIDDLE_RE.as_ptr().add(offset)),
                        B::load(Self::TWIDDLE_IM.as_ptr().add(offset)),
                        B::load(Self::TWIDDLE_RE.as_ptr().add(offset + lanes)),
                        B::load(Self::TWIDDLE_IM.as_ptr().add(offset + lanes)),
                    )
                };
                let sr = B::splat(pair_sums_re[pair]);
                let si = B::splat(pair_sums_im[pair]);
                let dr = B::splat(pair_diffs_re[pair]);
                let di = B::splat(pair_diffs_im[pair]);
                er0 = B::mul_add(sr, wr0, er0);
                ei0 = B::mul_add(si, wr0, ei0);
                or0 = B::mul_add(dr, wi0, or0);
                oi0 = B::mul_add(di, wi0, oi0);
                er1 = B::mul_add(sr, wr1, er1);
                ei1 = B::mul_add(si, wr1, ei1);
                or1 = B::mul_add(dr, wi1, or1);
                oi1 = B::mul_add(di, wi1, oi1);
                pair += 1;
            }
            for (offset, er, ei, or, oi) in [(0, er0, ei0, or0, oi0), (lanes, er1, ei1, or1, oi1)] {
                let (odd_re, odd_im) = if INVERSE {
                    (B::sub(zero, oi), or)
                } else {
                    (oi, B::sub(zero, or))
                };
                let low = output_start + k + offset + 1;
                let high = output_start + radix - k - offset - lanes;
                // SAFETY: both low and high batches are within the output buffer.
                unsafe {
                    B::store(output_re.add(low), B::add(er, odd_re));
                    B::store(output_im.add(low), B::add(ei, odd_im));
                    B::store(output_re.add(high), B::reverse_lanes(B::sub(er, odd_re)));
                    B::store(output_im.add(high), B::reverse_lanes(B::sub(ei, odd_im)));
                }
            }
            k += 2 * lanes;
        }
        let overlap = Self::overlap_tail(half, lanes);
        while k + lanes <= half || (overlap && k < half) {
            if overlap {
                k = k.min(half - lanes);
            }
            let mut even_re = B::splat(x0_re);
            let mut even_im = B::splat(x0_im);
            let mut odd_re = zero;
            let mut odd_im = zero;
            let mut pair = 0;
            while pair < half {
                // SAFETY: the last block contains at least one full vector here.
                let offset = Self::offset(pair, k);
                let (wr, wi) = unsafe {
                    (
                        B::load(Self::TWIDDLE_RE.as_ptr().add(offset)),
                        B::load(Self::TWIDDLE_IM.as_ptr().add(offset)),
                    )
                };
                even_re = B::mul_add(B::splat(pair_sums_re[pair]), wr, even_re);
                even_im = B::mul_add(B::splat(pair_sums_im[pair]), wr, even_im);
                odd_re = B::mul_add(B::splat(pair_diffs_re[pair]), wi, odd_re);
                odd_im = B::mul_add(B::splat(pair_diffs_im[pair]), wi, odd_im);
                pair += 1;
            }

            let (odd_out_re, odd_out_im) = if INVERSE {
                (B::sub(zero, odd_im), odd_re)
            } else {
                (odd_im, B::sub(zero, odd_re))
            };
            let low_start = output_start + k + 1;
            let high_start = output_start + radix - k - lanes;
            // SAFETY: low output frequencies are contiguous; reverse lanes
            // orders the paired high frequencies contiguously too.
            unsafe {
                B::store(output_re.add(low_start), B::add(even_re, odd_out_re));
                B::store(output_im.add(low_start), B::add(even_im, odd_out_im));
                B::store(
                    output_re.add(high_start),
                    B::reverse_lanes(B::sub(even_re, odd_out_re)),
                );
                B::store(
                    output_im.add(high_start),
                    B::reverse_lanes(B::sub(even_im, odd_out_im)),
                );
            }
            k += lanes;
        }

        while k < half {
            let mut even_re = x0_re;
            let mut even_im = x0_im;
            let mut odd_re = T::zero();
            let mut odd_im = T::zero();
            let mut pair = 0;
            while pair < half {
                let twiddle = Self::offset(pair, k);
                even_re = pair_sums_re[pair].mul_add(Self::TWIDDLE_RE[twiddle], even_re);
                even_im = pair_sums_im[pair].mul_add(Self::TWIDDLE_RE[twiddle], even_im);
                odd_re = pair_diffs_re[pair].mul_add(Self::TWIDDLE_IM[twiddle], odd_re);
                odd_im = pair_diffs_im[pair].mul_add(Self::TWIDDLE_IM[twiddle], odd_im);
                pair += 1;
            }
            let (odd_out_re, odd_out_im) = if INVERSE {
                (-odd_im, odd_re)
            } else {
                (odd_im, -odd_re)
            };
            let frequency = k + 1;
            output.write_re(output_start + frequency, even_re + odd_out_re);
            output.write_im(output_start + frequency, even_im + odd_out_im);
            output.write_re(output_start + radix - frequency, even_re - odd_out_re);
            output.write_im(output_start + radix - frequency, even_im - odd_out_im);
            k += 1;
        }
    }

    #[inline(always)]
    pub(crate) fn split(input: Split<T, N>) -> Split<T, N> {
        let scratch = CooleyBuffer::from_split(input);
        let mut output = CooleyBuffer::uninit();
        Self::combine_out_of_place::<T::Simd>(&scratch, &mut output, 0, N);
        output.into_split()
    }
}

#[test]
fn prime_coefficients_cover_each_pair_and_keep_vector_loads_contiguous() {
    fn check<T: FftRoots<N>, const N: usize>() {
        let half = N / 2;
        let lanes = T::Simd::LANES;
        let mut seen = [false; MAX_ODD_HALF * MAX_ODD_HALF];
        for pair in 0..half {
            let offset = |k| PrimeButterfly::<T, N, false, MAX_FACTORS>::offset(pair, k);
            for k in 0..half {
                let i = offset(k);
                assert!(i < half * half && !seen[i]);
                seen[i] = true;
                let start = k / (2 * lanes) * (2 * lanes);
                assert_eq!(i, offset(start) + (k - start));
            }
        }
    }
    // Include a short tail and a complete final vector group.
    check::<f32, 167>();
    check::<f64, 167>();
    check::<f32, 97>();
    check::<f64, 97>();
}
