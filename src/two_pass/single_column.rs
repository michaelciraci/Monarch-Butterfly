//! One column at a time, with the matrix in the output.
use super::schedule::height;
use crate::butterflies::{Butterfly, unrolled};
use crate::planner::Kernel;
use crate::roots::{directed, spread};
use crate::simd::Interleaved;
use crate::with_const::with_const;
use crate::{Complex, FftRoots, FftScalar, Vector};

pub(super) const fn kernel<T: FftScalar, const N: usize, const INVERSE: bool>() -> Kernel<T, N> {
    let rows = height(N, 1).expect("a length with two butterflies");
    with_const!(const HEIGHT = rows; with_width::<T, N, INVERSE, HEIGHT>())
}

const fn with_width<T: FftScalar, const N: usize, const INVERSE: bool, const HEIGHT: usize>()
-> Kernel<T, N> {
    with_const!(const WIDTH = N / HEIGHT; transform::<T, N, INVERSE, HEIGHT, WIDTH>)
}

#[cfg_attr(not(debug_assertions), inline(always))]
fn transform<
    T: FftScalar,
    const N: usize,
    const INVERSE: bool,
    const HEIGHT: usize,
    const WIDTH: usize,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let load = |x: &Complex<T>| Interleaved::<T>::new(T::Simd::splat_sample(x));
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
        let bins = Butterfly::<_, N, INVERSE>::run::<HEIGHT>(unrolled(|i| {
            load(&input[i * WIDTH + column])
        }));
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
    for bin in 0..HEIGHT {
        let bins =
            Butterfly::<_, N, INVERSE>::run::<WIDTH>(unrolled(|i| load(&output[i * HEIGHT + bin])));
        for (i, value) in bins.into_iter().enumerate() {
            output[i * HEIGHT + bin] = value.0.first_sample();
        }
    }
}
