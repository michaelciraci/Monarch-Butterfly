//! Coprime 2 × prime transforms, for targets without vectors. They took 2 to
//! 20% less time than `CooleyTukey` there. The staged engine runs the rest.
use super::PrimeButterfly;
use crate::fallback::CooleyBuffer;
#[cfg(test)]
use crate::fallback::{CooleyTukey, Split};
use crate::{factors::is_prime, Complex, FftRoots};

pub(crate) const fn twice_prime(n: usize) -> bool {
    n.is_multiple_of(2) && n / 2 > 31 && is_prime(n / 2)
}

// For N = 2p, index the input by (2j + pa) mod N. The two radix-2
// outputs feed independent p-point transforms. Bin k then reads the
// branch k mod 2 at frequency k mod p, with no inter-stage twiddles.
pub(crate) fn good_thomas_pair<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    assert!(twice_prime(N));
    let p = N / 2;
    let mut buffer = CooleyBuffer::<T, N>::uninit();
    // Initialize both complete halves before the in-place butterflies.
    for j in 0..p {
        let a = input[2 * j];
        let b = input[(2 * j + p) % N];
        buffer.write_re(j, a.re + b.re);
        buffer.write_im(j, a.im + b.im);
        buffer.write_re(j + p, a.re - b.re);
        buffer.write_im(j + p, a.im - b.im);
    }
    for start in [0, p] {
        PrimeButterfly::<T, N, INVERSE>::combine_in_place::<T::Simd>(&mut buffer, start, p);
    }
    for j in 0..p {
        let sum = Complex::new(buffer.read_re(j), buffer.read_im(j));
        let diff = Complex::new(buffer.read_re(j + p), buffer.read_im(j + p));
        // Adding the odd prime flips parity.
        (output[j], output[j + p]) = if j % 2 == 0 { (sum, diff) } else { (diff, sum) };
    }
}

#[test]
fn good_thomas_pair_preserves_bin_order() {
    assert!(!twice_prime(62));
    assert!(!twice_prime(98));
    assert!(!twice_prime(111));
    fn check<const N: usize, const INVERSE: bool>()
    where
        f64: FftRoots<N>,
    {
        let input = core::array::from_fn(|j| Complex::new((j % 11) as f64, (j % 7) as f64));
        let mut actual = [Complex::new(0.0, 0.0); N];
        good_thomas_pair::<f64, N, INVERSE>(&input, &mut actual);
        let expected = CooleyTukey::<N, INVERSE>::split(Split::from_complex(&input));
        for (k, value) in actual.iter().enumerate() {
            assert!((value.re - expected.re[k]).abs() < 1e-9, "real bin {k}");
            assert!(
                (value.im - expected.im[k]).abs() < 1e-9,
                "imaginary bin {k}"
            );
        }
    }
    check::<74, false>();
    check::<194, true>();
}
