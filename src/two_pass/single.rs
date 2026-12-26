//! One column at a time, for registers that hold one sample. The output holds
//! the matrix between the passes, and few values are live at once.
use super::schedule::radix;
use crate::butterflies::butterfly;
use crate::roots::{directed, spread};
use crate::simd::Interleaved;
use crate::with_const::with_const;
use crate::{Complex, FftRoots, FftScalar, SimdBackend};

type Kernel<T, const N: usize> = fn(&[Complex<T>; N], &mut [Complex<T>; N]);

pub(super) const fn kernel<T: FftScalar, const N: usize, const INVERSE: bool>() -> Kernel<T, N> {
    let height = radix(N).expect("a length with two butterflies");
    with_const!(height, H => columns::<T, N, INVERSE, H>())
}

const fn columns<T: FftScalar, const N: usize, const INVERSE: bool, const H: usize>() -> Kernel<T, N>
{
    with_const!(N / H, W => apply::<T, N, INVERSE, H, W>)
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn apply<
    T: FftScalar,
    const N: usize,
    const INVERSE: bool,
    const HEIGHT: usize,
    const WIDTH: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let load = |x: &Complex<T>| Interleaved::<T, false>(T::Simd::splat_sample(x));
    let roots = &const {
        let all = directed::<T, N, INVERSE>(<T as FftRoots<N>>::VALUES);
        let mut table = [spread(all[0]); N];
        let mut i = 0;
        while i < N {
            table[i] = spread(all[(i / HEIGHT) * (i % HEIGHT)]);
            i += 1;
        }
        table
    };
    for column in 0..WIDTH {
        let bins = butterfly::<_, N, INVERSE, HEIGHT, _>(|i| load(&input[i * WIDTH + column]));
        for (i, bin) in bins.into_iter().enumerate() {
            let index = column * HEIGHT + i;
            let value = if i == 0 {
                bin
            } else {
                let [re, im] = roots[index].each_ref().map(T::Simd::splat_sample);
                bin.signed_product(re, im)
            };
            output[index] = value.0.first_sample();
        }
    }
    // Each complete strided transform is read before writing its bins back
    // to disjoint residues modulo HEIGHT.
    for bin in 0..HEIGHT {
        let bins = butterfly::<_, N, INVERSE, WIDTH, _>(|i| load(&output[i * HEIGHT + bin]));
        for (i, value) in bins.into_iter().enumerate() {
            output[i * HEIGHT + bin] = value.0.first_sample();
        }
    }
}
