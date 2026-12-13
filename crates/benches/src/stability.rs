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

// Traverse 4 KiB in cache-line steps, then reverse the order in the same
// process. Use the recorded marker to check how the frames were lowered.
fn sweep() {
    macro_rules! frames {
        ($($i:literal),*) => {
            [$(stack::<{ 16 + 64 * $i }>),*]
        };
    }
    let mut frames = frames!(
        0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24,
        25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47,
        48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63
    );
    for _ in 0..2 {
        for frame in frames {
            frame("64,f32,forward", scan::measure_f32::<64, false>);
        }
        frames.reverse();
    }
}

// Use identical caller buffers and optimizer barriers for both libraries.
#[inline(never)]
fn borrowed<T, const N: usize>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
    iterations: u64,
    mut transform: impl FnMut(&[Complex<T>; N], &mut [Complex<T>; N]),
) -> Duration {
    let start = Instant::now();
    for _ in 0..iterations {
        transform(black_box(input), black_box(&mut *output));
        black_box(&*output);
    }
    start.elapsed()
}

#[inline(never)]
fn offsets<T: FftRoots<N> + FftRoots<64> + rustfft::FftNum, const N: usize, const INVERSE: bool>(
    label: &str,
    launch: usize,
) {
    // Leave space for the largest supported FFT and a 48-byte offset.
    const CAPACITY: usize = 200 + 48 / size_of::<Complex<f32>>();
    #[repr(align(64))]
    struct Aligned<T>([Complex<T>; CAPACITY]);
    let zero = Complex::new(T::zero(), T::zero());
    let mut src = Box::new(Aligned([zero; CAPACITY]));
    let mut dst = Box::new(Aligned([zero; CAPACITY]));
    let cast = <T as monarch_butterfly::FftScalar>::from_f64;
    let values: [Complex<T>; N] = std::array::from_fn(|i| {
        let i = cast(i as f64);
        Complex::new(i * cast(0.1) + cast(0.25), -(i * cast(0.05) + cast(0.1)))
    });
    let direction = if INVERSE {
        rustfft::FftDirection::Inverse
    } else {
        rustfft::FftDirection::Forward
    };
    let plan = rustfft::FftPlanner::<T>::new().plan_fft(N, direction);
    let mut scratch = vec![zero; plan.get_immutable_scratch_len()];
    let mut expected = values;
    plan.process(&mut expected);

    let mut layouts = [(0, 0), (16, 0), (32, 0), (48, 0), (0, 16), (0, 32), (0, 48)];
    let count = if matches!(N, 8 | 64) {
        layouts.len()
    } else {
        1
    };
    let layouts = &mut layouts[..count];
    layouts.rotate_left(launch % count);
    for &(a, b) in layouts.iter() {
        let i = a / size_of::<Complex<T>>();
        let j = b / size_of::<Complex<T>>();
        src.0[i..i + N].copy_from_slice(&values);
        let input: &[_; N] = src.0[i..i + N].try_into().unwrap();
        let output: &mut [_; N] = (&mut dst.0[j..j + N]).try_into().unwrap();
        assert_eq!(input.as_ptr().addr() % 64, a);
        assert_eq!(output.as_ptr().addr() % 64, b);

        let direct = if matches!(N, 32 | 128) {
            "rectangle"
        } else {
            "square"
        };
        let mut order = ["borrowed", "rustfft", direct, "wide", "narrow"];
        let controls = cfg!(all(
            feature = "planner-audit-batched",
            feature = "simd-audit-fma"
        ));
        let variants = match N {
            16 | 32 | 128 if controls => 3,
            64 if controls => 5,
            _ => 2,
        };
        if launch % 2 == 1 {
            order[..variants].reverse();
        }
        order[..variants].rotate_left((launch / 2) % variants);
        for mode in &order[..variants] {
            let tag = format!("{label},{mode},,{a},{b}");
            output.fill(zero);
            match *mode {
                "borrowed" => sample(&tag, |n| {
                    borrowed(input, output, n, |x, y| {
                        *y = if INVERSE {
                            ifft::<N, _, _>(x)
                        } else {
                            fft::<N, _, _>(x)
                        };
                    })
                }),
                "rustfft" => sample(&tag, |n| {
                    borrowed(input, output, n, |x, y| {
                        plan.process_immutable_with_scratch(x, y, &mut scratch);
                    })
                }),
                #[cfg(all(feature = "planner-audit-batched", feature = "simd-audit-fma"))]
                "rectangle" => sample(&tag, |n| {
                    borrowed(input, output, n, |x, y| {
                        *y = monarch_butterfly::audit_rectangle::<T, N, INVERSE>(x);
                    })
                }),
                #[cfg(all(feature = "planner-audit-batched", feature = "simd-audit-fma"))]
                "square" => sample(&tag, |n| {
                    borrowed(input, output, n, |x, y| {
                        *y = monarch_butterfly::audit_square::<T, N, INVERSE>(x);
                    })
                }),
                #[cfg(all(feature = "planner-audit-batched", feature = "simd-audit-fma"))]
                "wide" | "narrow" => {
                    let x = input.as_slice().try_into().unwrap();
                    let y: &mut [_; 64] = output.as_mut_slice().try_into().unwrap();
                    // Both widths have the same entry point and inlining policy.
                    macro_rules! width {
                        ($narrow:literal) => {
                            sample(&tag, |n| {
                                borrowed::<T, 64>(x, y, n, |x, y| {
                                    *y = monarch_butterfly::audit_fft64::<T, INVERSE, $narrow>(x);
                                })
                            })
                        };
                    }
                    if *mode == "wide" {
                        width!(false);
                    } else {
                        width!(true);
                    }
                }
                _ => unreachable!(),
            }
            let tolerance = if size_of::<T>() == 4 {
                cast(1e-3)
            } else {
                cast(1e-8)
            };
            for (got, want) in output.iter().zip(expected) {
                assert!(
                    (*got - want).norm() <= tolerance * (T::one() + want.norm()),
                    "wrong result at {tag}"
                );
            }
        }
    }
}

pub fn main(groups: &[[scan::Case; 4]]) {
    let mut args = std::env::args().skip(1);
    let launch: Option<usize> = match args.next().as_deref() {
        Some("--stability") => Some(args.next().unwrap().parse().unwrap()),
        Some("--stack-sweep") => None,
        _ => return scan::main(groups),
    };
    let warmup = Instant::now();
    while warmup.elapsed() < Duration::from_millis(500) {
        if launch.is_some() {
            scan::measure_f32::<8, false>(1000);
        } else {
            scan::measure_f32::<64, false>(1000);
        }
    }
    println!(
        "size,precision,direction,mode,padding,input_mod64,output_mod64,stack_mod4096,round,iterations,cpu_start,cpu_end,ns"
    );
    let Some(launch) = launch else { return sweep() };
    macro_rules! probe {
        ($n:literal, $ty:ty, $measure:ident, $inverse:literal, $direction:literal) => {{
            let label = concat!(stringify!($n), ",", stringify!($ty), ",", $direction);
            if matches!($n, 8 | 64) {
                let mut frames = [stack::<16>, stack::<32>, stack::<48>, stack::<64>];
                frames.rotate_left(launch % 4);
                for frame in frames {
                    frame(label, scan::$measure::<$n, $inverse>);
                }
            }
            offsets::<$ty, $n, $inverse>(label, launch);
        }};
    }
    macro_rules! size {
        ($n:literal) => {{
            probe!($n, f32, measure_f32, false, "forward");
            probe!($n, f32, measure_f32, true, "inverse");
            probe!($n, f64, measure_f64, false, "forward");
            probe!($n, f64, measure_f64, true, "inverse");
        }};
    }
    size!(8);
    size!(64);
    for n in args {
        match n.as_str() {
            "16" => size!(16),
            "17" => size!(17),
            "24" => size!(24),
            "32" => size!(32),
            "36" => size!(36),
            "40" => size!(40),
            "44" => size!(44),
            "48" => size!(48),
            "60" => size!(60),
            "72" => size!(72),
            "80" => size!(80),
            "88" => size!(88),
            "96" => size!(96),
            "120" => size!(120),
            "128" => size!(128),
            "132" => size!(132),
            "144" => size!(144),
            "160" => size!(160),
            "176" => size!(176),
            "192" => size!(192),
            _ => panic!("unexpected extra size {n}"),
        }
    }
}
