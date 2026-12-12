//! Optional driver for the focused audit. Normal scans and verification still
//! call the standard driver, including the same by-value timing functions.
#[path = "scan_support.rs"]
mod scan;
pub use scan::cases;

use monarch_butterfly::{FftRoots, fft, ifft};
use num_complex::Complex;
use std::hint::black_box;
use std::time::{Duration, Instant};

#[cfg(target_os = "linux")]
fn cpu() -> i32 {
    unsafe extern "C" {
        fn sched_getcpu() -> i32;
    }
    // SAFETY: sched_getcpu takes no parameters and returns the calling CPU or -1.
    unsafe { sched_getcpu() }
}

#[cfg(not(target_os = "linux"))]
fn cpu() -> i32 {
    -1
}

#[inline(never)]
fn sample(label: &str, mut measure: impl FnMut(u64) -> Duration) {
    let mut iterations = 256_u64;
    while measure(iterations) < Duration::from_millis(2) {
        iterations = iterations.checked_mul(2).expect("calibration overflow");
    }
    // This identifies stack layout across launches, not compiler temporaries.
    let stack = std::ptr::from_ref(black_box(&iterations)).addr() % 4096;
    for round in 1..=5 {
        let before = cpu();
        let elapsed = measure(iterations);
        let after = cpu();
        let ns = elapsed.as_nanos() as f64 / iterations as f64;
        println!("{label},{stack},{round},{iterations},{before},{after},{ns:.6}");
    }
}

// Shift the caller's frame while calling the same by-value function. Check
// stack_mod4096 in the results since the compiler can round frame sizes.
#[inline(never)]
fn stack<const PAD: usize>(label: &str, measure: fn(u64) -> Duration) {
    let padding = [0u8; PAD];
    black_box(&padding);
    sample(&format!("{label},value,{PAD},,"), black_box(measure));
    black_box(&padding);
}

#[inline(never)]
fn borrowed<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
    iterations: u64,
) -> Duration {
    let start = Instant::now();
    for _ in 0..iterations {
        *black_box(&mut *output) = if INVERSE {
            ifft::<N, _, _>(black_box(input))
        } else {
            fft::<N, _, _>(black_box(input))
        };
    }
    start.elapsed()
}

#[inline(never)]
fn offsets<T: FftRoots<N>, const N: usize, const INVERSE: bool>(label: &str, launch: usize) {
    // Slide one buffer at a time. All offsets use the same compiled loop.
    #[repr(align(64))]
    struct Aligned<T>([Complex<T>; 72]);
    let zero = Complex::new(T::zero(), T::zero());
    let mut src = Box::new(Aligned([zero; 72]));
    let mut dst = Box::new(Aligned([zero; 72]));
    let values: [Complex<T>; N] = std::array::from_fn(|i| {
        let i = T::from_f64(i as f64);
        Complex::new(
            i * T::from_f64(0.1) + T::from_f64(0.25),
            -(i * T::from_f64(0.05) + T::from_f64(0.1)),
        )
    });
    let expected = if INVERSE {
        ifft::<N, _, _>(values)
    } else {
        fft::<N, _, _>(values)
    };
    let mut layouts = [(0, 0), (16, 0), (32, 0), (48, 0), (0, 16), (0, 32), (0, 48)];
    let count = layouts.len();
    layouts.rotate_left(launch % count);
    for (a, b) in layouts {
        let i = a / size_of::<Complex<T>>();
        let j = b / size_of::<Complex<T>>();
        let input = &mut src.0[i..i + N];
        input.copy_from_slice(&values);
        let input: &[_; N] = (&*input).try_into().unwrap();
        let output: &mut [_; N] = (&mut dst.0[j..j + N]).try_into().unwrap();
        assert_eq!(input.as_ptr().addr() % 64, a);
        assert_eq!(output.as_ptr().addr() % 64, b);
        let tag = format!("{label},borrowed,,{a},{b}");
        sample(&tag, |iterations| {
            borrowed::<T, N, INVERSE>(input, output, iterations)
        });
        // Allow for rounding differences between borrowed and by-value calls.
        let tolerance = T::epsilon() * T::from_f64(128.0);
        for (got, want) in output.iter().zip(expected) {
            let scale = T::one() + want.re.abs() + want.im.abs();
            assert!(
                (*got - want).norm() <= tolerance * scale,
                "wrong result at {tag}"
            );
        }
    }
}

pub fn main(groups: &[[scan::Case; 4]]) {
    let mut args = std::env::args().skip(1);
    if args.next().as_deref() != Some("--stability") {
        return scan::main(groups);
    }
    let launch: usize = args.next().unwrap().parse().unwrap();
    let warmup = Instant::now();
    while warmup.elapsed() < Duration::from_millis(500) {
        scan::measure_f32::<8, false>(1000);
    }
    println!(
        "size,precision,direction,mode,padding,input_mod64,output_mod64,stack_mod4096,round,iterations,cpu_start,cpu_end,ns"
    );
    macro_rules! probe {
        ($n:literal, $ty:ty, $measure:ident, $inverse:literal, $direction:literal) => {{
            let label = concat!(stringify!($n), ",", stringify!($ty), ",", $direction);
            let mut frames = [stack::<16>, stack::<32>, stack::<48>, stack::<64>];
            frames.rotate_left(launch % 4);
            for frame in frames {
                frame(label, scan::$measure::<$n, $inverse>);
            }
            offsets::<$ty, $n, $inverse>(label, launch);
        }};
    }
    macro_rules! size {
        ($n:literal) => {
            probe!($n, f32, measure_f32, false, "forward");
            probe!($n, f32, measure_f32, true, "inverse");
            probe!($n, f64, measure_f64, false, "forward");
            probe!($n, f64, measure_f64, true, "inverse");
        };
    }
    size!(8);
    size!(64);
}
