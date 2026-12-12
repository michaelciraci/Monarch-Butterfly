//! SIMD lanes hold independent transforms. Store their spectra in the order
//! consumed by the outer stages, including any scalar remainder.
#[cfg(feature = "planner-audit-batched")]
use super::Butterfly9;
use super::{scalar_twiddle, Complex, FftRoots, Radix2Butterfly};
use super::{ComplexVector, FftScalar, ScalarBackend, SimdBackend, Split, MAX_SIMD_LANES};

#[inline(always)]
pub(super) fn radix4<T: FftScalar, B: SimdBackend<T>, const INVERSE: bool>(
    [a, b, c, d]: [ComplexVector<B::Vector>; 4],
) -> [ComplexVector<B::Vector>; 4] {
    let add = |a: ComplexVector<B::Vector>, b: ComplexVector<B::Vector>| ComplexVector {
        re: B::add(a.re, b.re),
        im: B::add(a.im, b.im),
    };
    let sub = |a: ComplexVector<B::Vector>, b: ComplexVector<B::Vector>| ComplexVector {
        re: B::sub(a.re, b.re),
        im: B::sub(a.im, b.im),
    };
    let even = add(a, c);
    let odd = add(b, d);
    let diff = sub(a, c);
    let rotated = if INVERSE { sub(d, b) } else { sub(b, d) };
    let turn = ComplexVector {
        re: rotated.im,
        im: B::sub(B::splat(T::zero()), rotated.re),
    };
    [
        add(even, odd),
        add(diff, turn),
        sub(even, odd),
        sub(diff, turn),
    ]
}

#[inline(always)]
fn batch<T: FftScalar, B: SimdBackend<T>, const N: usize, const L: usize>(
    input: &[Complex<T>; N],
    output: &mut Split<T, N>,
    start: usize,
    inner: usize,
    butterfly: impl Fn([ComplexVector<B::Vector>; L]) -> [ComplexVector<B::Vector>; L],
) {
    const { assert!(B::LANES > 0 && B::LANES <= MAX_SIMD_LANES) };
    let stride = N / L;
    assert!(start + B::LANES <= stride);
    let values = butterfly(core::array::from_fn(|j| {
        let i = j * stride + start;
        let (re, im) = B::load_complex(&input[i..i + B::LANES]);
        ComplexVector { re, im }
    }));
    // Transpose the batches and reverse the outer two radix digits here,
    // so each following combine sees contiguous child spectra.
    let outer = stride / inner;
    for (k, value) in values.iter().enumerate() {
        let mut re = [T::zero(); MAX_SIMD_LANES];
        let mut im = [T::zero(); MAX_SIMD_LANES];
        // SAFETY: the buffers have at least B::LANES elements.
        unsafe {
            B::store(re.as_mut_ptr(), value.re);
            B::store(im.as_mut_ptr(), value.im);
        }
        for lane in 0..B::LANES {
            let col = start + lane;
            let index = L * ((col % outer) * inner + col / outer) + k;
            output.re[index] = re[lane];
            output.im[index] = im[lane];
        }
    }
}

// Pass the function items by value. Borrowing them introduced an outlined
// call per batch in the optimized AArch64 12-point path.
#[inline(always)]
pub(super) fn rows<T: FftScalar, B: SimdBackend<T>, const N: usize, const L: usize>(
    input: &[Complex<T>; N],
    output: &mut Split<T, N>,
    inner: usize,
    vector: impl Copy + Fn([ComplexVector<B::Vector>; L]) -> [ComplexVector<B::Vector>; L],
    scalar: impl Copy + Fn([ComplexVector<[T; 1]>; L]) -> [ComplexVector<[T; 1]>; L],
) {
    assert!(N.is_multiple_of(L * inner));
    let mut col = 0;
    while col + B::LANES <= N / L {
        batch::<T, B, N, L>(input, output, col, inner, vector);
        col += B::LANES;
    }
    while col < N / L {
        batch::<T, ScalarBackend<T>, N, L>(input, output, col, inner, scalar);
        col += 1;
    }
}

#[cfg(feature = "planner-audit-batched")]
#[inline(always)]
fn butterfly8<T: FftScalar, B: SimdBackend<T>, const INVERSE: bool>(
    x: [ComplexVector<B::Vector>; 8],
) -> [ComplexVector<B::Vector>; 8] {
    let even = radix4::<T, B, INVERSE>([x[0], x[2], x[4], x[6]]);
    let mut odd = radix4::<T, B, INVERSE>([x[1], x[3], x[5], x[7]]);
    // W8 and W8^3 have equal-magnitude components. Rotate by ±i for W8^2.
    let scale = B::splat(T::FRAC_1_SQRT_2());
    let turn = |v: ComplexVector<B::Vector>| {
        let zero = B::splat(T::zero());
        if INVERSE {
            ComplexVector {
                re: B::sub(zero, v.im),
                im: v.re,
            }
        } else {
            ComplexVector {
                re: v.im,
                im: B::sub(zero, v.re),
            }
        }
    };
    let add = |a: ComplexVector<B::Vector>, b: ComplexVector<B::Vector>| ComplexVector {
        re: B::add(a.re, b.re),
        im: B::add(a.im, b.im),
    };
    let sub = |a: ComplexVector<B::Vector>, b: ComplexVector<B::Vector>| ComplexVector {
        re: B::sub(a.re, b.re),
        im: B::sub(a.im, b.im),
    };
    let scaled = |v: ComplexVector<B::Vector>| ComplexVector {
        re: B::mul(v.re, scale),
        im: B::mul(v.im, scale),
    };
    odd[1] = scaled(add(odd[1], turn(odd[1])));
    odd[2] = turn(odd[2]);
    odd[3] = scaled(sub(turn(odd[3]), odd[3]));
    core::array::from_fn(|k| {
        if k < 4 {
            add(even[k], odd[k])
        } else {
            sub(even[k - 4], odd[k - 4])
        }
    })
}

// B controls only the first batch. All combines use T::Simd.
#[cfg(feature = "planner-audit-batched")]
#[inline(always)]
pub(super) fn apply_complex<
    T: FftRoots<N>,
    B: SimdBackend<T>,
    const N: usize,
    const INVERSE: bool,
>(
    input: &[Complex<T>; N],
    _: core::marker::PhantomData<B>,
) -> [Complex<T>; N] {
    if N == 8 {
        // Decimation in frequency puts even and odd bins in separate
        // four-point transforms. Only the two diagonal roots need scaling.
        let delta = |i: usize| input[i] - input[i + 4];
        let turn = |x: Complex<T>| {
            if INVERSE {
                Complex::new(-x.im, x.re)
            } else {
                Complex::new(x.im, -x.re)
            }
        };
        let scale = T::FRAC_1_SQRT_2();
        let diffs = [
            delta(0),
            (delta(1) + turn(delta(1))) * scale,
            turn(delta(2)),
            (turn(delta(3)) - delta(3)) * scale,
        ];
        let lane = |x: Complex<T>| ComplexVector {
            re: [x.re],
            im: [x.im],
        };
        let even = radix4::<T, ScalarBackend<T>, INVERSE>(core::array::from_fn(|i| {
            lane(input[i] + input[i + 4])
        }));
        let odd = radix4::<T, ScalarBackend<T>, INVERSE>(diffs.map(lane));
        return core::array::from_fn(|i| {
            let y = if i % 2 == 0 { even[i / 2] } else { odd[i / 2] };
            Complex::new(y.re[0], y.im[0])
        });
    }
    let mut rows_out = Split {
        re: [T::zero(); N],
        im: [T::zero(); N],
    };
    if N.is_multiple_of(9) {
        rows::<T, B, N, 9>(
            input,
            &mut rows_out,
            4,
            Butterfly9::<T, N, INVERSE>::apply::<B>,
            Butterfly9::<T, N, INVERSE>::apply::<ScalarBackend<T>>,
        );
        Radix2Butterfly::<N, INVERSE>::finish_batched::<T, 36>(&mut rows_out);
    } else if N == 32 {
        // Eight four-point transforms fill even an eight-lane batch.
        // Combine them as two 16-point spectra and one final radix-2.
        rows::<T, B, N, 4>(
            input,
            &mut rows_out,
            4,
            radix4::<T, B, INVERSE>,
            radix4::<T, ScalarBackend<T>, INVERSE>,
        );
        Radix2Butterfly::<N, INVERSE>::finish_batched::<T, 16>(&mut rows_out);
    } else {
        rows::<T, B, N, 8>(
            input,
            &mut rows_out,
            4,
            butterfly8::<T, B, INVERSE>,
            butterfly8::<T, ScalarBackend<T>, INVERSE>,
        );
        Radix2Butterfly::<N, INVERSE>::finish_batched::<T, 32>(&mut rows_out);
    }
    interleave(&rows_out)
}

#[inline(always)]
pub(super) fn interleave<T: Copy, const N: usize>(result: &Split<T, N>) -> [Complex<T>; N] {
    core::array::from_fn(|i| Complex::new(result.re[i], result.im[i]))
}

impl<const N: usize, const INVERSE: bool> Radix2Butterfly<N, INVERSE> {
    // BLOCK is the length after joining four base transforms. The layout
    // produced by rows() lets both stages consume contiguous spectra.
    #[inline(always)]
    pub(super) fn finish_batched<T: FftRoots<N>, const BLOCK: usize>(mut rows: &mut Split<T, N>) {
        assert!(BLOCK.is_multiple_of(4) && N.is_multiple_of(BLOCK));
        radix4_stage!(rows, BLOCK);
        match N / BLOCK {
            1 => {}
            2 => {
                radix2_stage!(rows, N);
            }
            4 => {
                radix4_stage!(rows, N);
            }
            _ => unreachable!(),
        }
    }
}
