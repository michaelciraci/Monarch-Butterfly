//! Experimental mixed-radix plans with independent 12-point transforms in SIMD lanes.
use super::{
    batched::{self, radix4},
    vector_radix3, Complex, ComplexVector, CooleyBuffer, CooleyTukey, FftRoots, FftScalar,
    Radix2Butterfly, ScalarBackend, SimdBackend, Split,
};

// Good-Thomas: n = 4a + 3b (mod 12) gives independent length-3 and
// length-4 transforms. Bin k is at (k mod 3, k mod 4), with no twiddles.
#[inline(always)]
fn butterfly<T: FftScalar, B: SimdBackend<T>, const INVERSE: bool>(
    x: [ComplexVector<B::Vector>; 12],
) -> [ComplexVector<B::Vector>; 12] {
    let a = radix4::<T, B, INVERSE>([x[0], x[3], x[6], x[9]]);
    let b = radix4::<T, B, INVERSE>([x[4], x[7], x[10], x[1]]);
    let c = radix4::<T, B, INVERSE>([x[8], x[11], x[2], x[5]]);
    let rows: [_; 4] = core::array::from_fn(|j| vector_radix3::<T, B, INVERSE>(a[j], b[j], c[j]));
    core::array::from_fn(|k| rows[k % 4][k % 3])
}

// N = 12 * inner * outer. A unit radix means that stage is absent.
pub(super) const fn inner_radix(n: usize) -> Option<usize> {
    match n {
        12 | 84 => Some(1),
        72 | 144 => Some(3),
        96 | 192 => Some(4),
        _ => None,
    }
}

#[inline(always)]
pub(super) fn apply_complex<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
) -> [Complex<T>; N] {
    let inner = inner_radix(N).expect("unsupported 12-point plan");
    let outer = N / (12 * inner);
    let mut rows = Split {
        re: [T::zero(); N],
        im: [T::zero(); N],
    };
    batched::rows::<T, T::Simd, N, 12>(
        input,
        &mut rows,
        inner,
        butterfly::<T, T::Simd, INVERSE>,
        butterfly::<T, ScalarBackend<T>, INVERSE>,
    );
    if N == 12 {
        return batched::interleave(&rows);
    }
    // When the first combine is radix 4, the rows are already in the
    // layout used by the power-of-two stages and their const twiddle tables.
    if inner == 4 {
        Radix2Butterfly::<N, INVERSE>::finish_batched::<T, 48>(&mut rows);
        return batched::interleave(&rows);
    }
    let mut buffer = CooleyBuffer::from_split(rows);
    if inner == 3 {
        for row in 0..outer {
            CooleyTukey::<N, INVERSE>::combine_radix3_range_in_place::<T, T::Simd>(
                &mut buffer,
                row * 36,
                12,
                outer,
            );
        }
    }
    let len = 12 * inner;
    match outer {
        2 => CooleyTukey::<N, INVERSE>::combine_radix2_range_in_place::<T, T::Simd>(
            &mut buffer,
            0,
            len,
            1,
        ),
        4 => CooleyTukey::<N, INVERSE>::combine_radix4_range_in_place::<T, T::Simd>(
            &mut buffer,
            0,
            len,
            1,
        ),
        7 => CooleyTukey::<N, INVERSE>::combine_radix_range_in_place::<0, T, T::Simd>(
            &mut buffer,
            0,
            len,
            7,
            1,
        ),
        _ => unreachable!(),
    }
    batched::interleave(&buffer.into_split())
}
