use core::any::TypeId;
use num_complex::Complex;
use num_traits::{Float, FloatConst};

const MAX_LEN: usize = 16;

/// Returns the forward FFT of exactly `N` samples, where `1 <= N <= 16`.
///
/// # Panics
/// Panics if `N` is outside the supported range or the input length is not `N`.
pub fn fft<const N: usize, T: Float + FloatConst + 'static, A: AsRef<[Complex<T>]>>(
    input: A,
) -> [Complex<T>; N] {
    const {
        assert!(
            N >= 1 && N <= MAX_LEN,
            "FFT size must be between 1 and MAX_LEN"
        );
    }
    transform::<N, false, T>(input.as_ref())
}

/// Returns the unnormalized inverse FFT of exactly `N` samples, where `1 <= N <= 16`.
///
/// # Panics
/// Panics if `N` is outside the supported range or the input length is not `N`.
pub fn ifft<const N: usize, T: Float + FloatConst + 'static, A: AsRef<[Complex<T>]>>(
    input: A,
) -> [Complex<T>; N] {
    const {
        assert!(
            N >= 1 && N <= MAX_LEN,
            "FFT size must be between 1 and MAX_LEN"
        );
    }
    transform::<N, true, T>(input.as_ref())
}

#[inline]
fn transform_array<const N: usize, const INVERSE: bool, T: Float + FloatConst + 'static>(
    input: [Complex<T>; N],
) -> [Complex<T>; N] {
    match N {
        1 => adapt(fft1(adapt(input))),
        2 => adapt(fft2(adapt(input))),
        3 => adapt(prime::<3, 1, INVERSE, T>(adapt(input))),
        4 => adapt(compose::<4, 2, 2, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<2, INVERSE, T>,
        )),
        5 => adapt(prime::<5, 2, INVERSE, T>(adapt(input))),
        6 => adapt(compose::<6, 2, 3, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<3, INVERSE, T>,
        )),
        7 => adapt(prime::<7, 3, INVERSE, T>(adapt(input))),
        8 => adapt(compose::<8, 2, 4, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<4, INVERSE, T>,
        )),
        9 => adapt(compose::<9, 3, 3, INVERSE, T>(
            adapt(input),
            transform_array::<3, INVERSE, T>,
            transform_array::<3, INVERSE, T>,
        )),
        10 => adapt(compose::<10, 2, 5, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<5, INVERSE, T>,
        )),
        11 => adapt(prime::<11, 5, INVERSE, T>(adapt(input))),
        12 => adapt(compose::<12, 2, 6, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<6, INVERSE, T>,
        )),
        13 => adapt(prime::<13, 6, INVERSE, T>(adapt(input))),
        14 => adapt(compose::<14, 2, 7, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<7, INVERSE, T>,
        )),
        15 => adapt(compose::<15, 3, 5, INVERSE, T>(
            adapt(input),
            transform_array::<3, INVERSE, T>,
            transform_array::<5, INVERSE, T>,
        )),
        16 => adapt(compose::<16, 2, 8, INVERSE, T>(
            adapt(input),
            transform_array::<2, INVERSE, T>,
            transform_array::<8, INVERSE, T>,
        )),
        _ => unreachable!(),
    }
}

// Each match arm supplies concrete sizes. `adapt` converts that arm's result
// back to the public return type; validation ensures N is the selected size.
#[inline(always)]
fn transform<const N: usize, const INVERSE: bool, T: Float + FloatConst + 'static>(
    input: &[Complex<T>],
) -> [Complex<T>; N] {
    const {
        assert!(
            N >= 1 && N <= MAX_LEN,
            "FFT size must be between 1 and MAX_LEN"
        );
    }
    assert_eq!(input.len(), N, "input length must match FFT size");

    let array = core::array::from_fn(|i| input[i]);
    transform_array::<N, INVERSE, T>(array)
}

#[inline(always)]
fn adapt<const N: usize, const M: usize, T: Float>(bins: [Complex<T>; M]) -> [Complex<T>; N] {
    debug_assert_eq!(N, M);
    core::array::from_fn(|i| bins[i])
}

trait FastFromF64: Sized {
    fn fast_from_f64(v: f64) -> Self;
}

impl FastFromF64 for f32 {
    #[inline(always)]
    fn fast_from_f64(v: f64) -> Self {
        v as f32
    }
}

impl FastFromF64 for f64 {
    #[inline(always)]
    fn fast_from_f64(v: f64) -> Self {
        v
    }
}

#[inline(always)]
fn from_f64_internal<T: Float + FloatConst + 'static>(v: f64) -> T {
    if TypeId::of::<T>() == TypeId::of::<f32>() {
        let x = f32::fast_from_f64(v);
        // SAFETY: Checked that `T` is `f32`, which matches `x`'s size and alignment.
        unsafe { core::mem::transmute_copy(&x) }
    } else if TypeId::of::<T>() == TypeId::of::<f64>() {
        let x = f64::fast_from_f64(v);
        // SAFETY: Checked that `T` is `f64`, which matches `x`'s size and alignment.
        unsafe { core::mem::transmute_copy(&x) }
    } else {
        T::from(v).unwrap_or_else(|| unreachable!())
    }
}

// Roots are computed at compile time. The direction only changes their sign.
struct Roots<const N: usize>;

impl<const N: usize> Roots<N> {
    const VALUES: [Complex<f64>; N] = {
        const { assert!(N >= 1, "FFT root table requires N >= 1") };
        let mut roots = [Complex::new(0.0, 0.0); N];
        let mut i = 0;
        while i < N {
            let angle = core::f64::consts::TAU * i as f64 / N as f64;
            roots[i] = Complex::new(trig_const::cos(angle), trig_const::sin(angle));
            i += 1;
        }
        roots
    };
}

struct PrimeRoots<const N: usize, const HALF: usize>;

impl<const N: usize, const HALF: usize> PrimeRoots<N, HALF> {
    const TABLE: [[Complex<f64>; HALF]; HALF] = {
        let mut table = [[Complex::new(0.0, 0.0); HALF]; HALF];
        let mut k_idx = 0;
        while k_idx < HALF {
            let mut r_idx = 0;
            while r_idx < HALF {
                let power = ((k_idx + 1) * (r_idx + 1)) % N;
                table[k_idx][r_idx] = twiddle::<N, true>(power);
                r_idx += 1;
            }
            k_idx += 1;
        }
        table
    };
}

struct ComposeTwiddles<const N: usize, const A: usize, const B: usize, const INVERSE: bool>;

impl<const N: usize, const A: usize, const B: usize, const INVERSE: bool>
    ComposeTwiddles<N, A, B, INVERSE>
{
    const TABLE: [[Complex<f64>; B]; A] = {
        const { assert!(A > 0 && B > 0 && N == A * B) };
        let mut table = [[Complex::new(1.0, 0.0); B]; A];
        let mut row = 0;
        while row < A {
            let mut k = 0;
            while k < B {
                if row > 0 && k > 0 {
                    table[row][k] = twiddle::<N, INVERSE>(row * k);
                }
                k += 1;
            }
            row += 1;
        }
        table
    };
}

const fn twiddle<const N: usize, const INVERSE: bool>(power: usize) -> Complex<f64> {
    let root = Roots::<N>::VALUES[power % N];
    let im = if INVERSE { root.im } else { -root.im };
    Complex::new(root.re, im)
}

#[inline(always)]
fn fft1<T: Float>(input: [Complex<T>; 1]) -> [Complex<T>; 1] {
    input
}

#[inline(always)]
fn fft2<T: Float>([a, b]: [Complex<T>; 2]) -> [Complex<T>; 2] {
    [a + b, a - b]
}

#[inline(always)]
fn prime<
    const N: usize,
    const HALF: usize,
    const INVERSE: bool,
    T: Float + FloatConst + 'static,
>(
    input: [Complex<T>; N],
) -> [Complex<T>; N] {
    const { assert!(N >= 3 && N % 2 == 1 && HALF == N / 2) };

    // 1. Form symmetric and antisymmetric pairs once:
    //    sums[r - 1]  = input[r] + input[N - r]
    //    diffs[r - 1] = input[r] - input[N - r]
    let sums: [Complex<T>; HALF] =
        core::array::from_fn(|r_idx| input[r_idx + 1] + input[N - 1 - r_idx]);
    let diffs: [Complex<T>; HALF] =
        core::array::from_fn(|r_idx| input[r_idx + 1] - input[N - 1 - r_idx]);

    // 2. DC bin (k = 0)
    let mut dc = input[0];
    let mut i = 0;
    while i < HALF {
        dc = dc + sums[i];
        i += 1;
    }

    // 3. Positive-frequency half (k = 1..=HALF), mirroring into N - k
    let halves: [(Complex<T>, Complex<T>); HALF] = core::array::from_fn(|k_idx| {
        let mut even = input[0];
        let mut raw_odd = Complex::new(T::zero(), T::zero());

        let mut r_idx = 0;
        while r_idx < HALF {
            let root = PrimeRoots::<N, HALF>::TABLE[k_idx][r_idx];
            let re = from_f64_internal::<T>(root.re);
            let im = from_f64_internal::<T>(root.im);
            even = even + sums[r_idx] * re;
            raw_odd = raw_odd + diffs[r_idx] * im;
            r_idx += 1;
        }

        let odd = rotate_odd::<INVERSE, T>(raw_odd);

        (even + odd, even - odd)
    });

    // 4. Assemble output array in SSA form
    core::array::from_fn(|k| {
        if k == 0 {
            dc
        } else if k <= HALF {
            halves[k - 1].0
        } else {
            halves[N - 1 - k].1
        }
    })
}

// A and B are independent const parameters because stable Rust cannot use
// N / A as an array length or as a const argument to a child transform.
#[inline(always)]
fn compose<
    const N: usize,
    const A: usize,
    const B: usize,
    const INVERSE: bool,
    T: Float + FloatConst + 'static,
>(
    input: [Complex<T>; N],
    fft_a: impl Fn([Complex<T>; A]) -> [Complex<T>; A],
    fft_b: impl Fn([Complex<T>; B]) -> [Complex<T>; B],
) -> [Complex<T>; N] {
    const { assert!(A > 0 && B > 0 && N == A * B && N <= MAX_LEN) };

    let rows: [[Complex<T>; B]; A] =
        core::array::from_fn(|row| fft_b(core::array::from_fn(|i| input[row + A * i])));

    let columns: [[Complex<T>; A]; B] = core::array::from_fn(|k| {
        fft_a(core::array::from_fn(|row| {
            let value = rows[row][k];
            if row == 0 || k == 0 {
                value
            } else {
                let tw = ComposeTwiddles::<N, A, B, INVERSE>::TABLE[row][k];
                let w = Complex::new(from_f64_internal::<T>(tw.re), from_f64_internal::<T>(tw.im));
                value * w
            }
        }))
    });

    core::array::from_fn(|k| columns[k % B][k / B])
}

#[inline(always)]
fn rotate_odd<const INVERSE: bool, T: Float>(raw_odd: Complex<T>) -> Complex<T> {
    if INVERSE {
        Complex::new(-raw_odd.im, raw_odd.re)
    } else {
        Complex::new(raw_odd.im, -raw_odd.re)
    }
}

const fn smallest_factor(n: usize) -> usize {
    if n % 2 == 0 {
        return 2;
    }
    if n % 3 == 0 {
        return 3;
    }
    if n % 5 == 0 {
        return 5;
    }
    let mut d = 7;
    while d * d <= n {
        if n % d == 0 {
            return d;
        }
        d += 2;
    }
    n
}

const fn is_prime(n: usize) -> bool {
    n >= 2 && smallest_factor(n) == n
}
