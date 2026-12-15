//! Optional driver for the focused audit. Normal scans and verification still
//! call the standard driver, including the same by-value timing functions.
#[path = "scan_support.rs"]
mod scan;
pub use scan::cases;

#[path = "buffers.rs"]
mod buffers;
use scan::api;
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
            buffers::compare::<$ty, $n, $inverse>(
                launch,
                matches!($n, 8 | 64),
                |mode, a, b, run| {
                    sample(&format!("{label},{mode},,{a},{b}"), run);
                },
            );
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
            "12" => size!(12),
            "16" => size!(16),
            "17" => size!(17),
            "18" => size!(18),
            "24" => size!(24),
            "27" => size!(27),
            "28" => size!(28),
            "32" => size!(32),
            "33" => size!(33),
            "36" => size!(36),
            "40" => size!(40),
            "42" => size!(42),
            "44" => size!(44),
            "45" => size!(45),
            "48" => size!(48),
            "54" => size!(54),
            "56" => size!(56),
            "60" => size!(60),
            "63" => size!(63),
            "66" => size!(66),
            "72" => size!(72),
            "77" => size!(77),
            "80" => size!(80),
            "81" => size!(81),
            "84" => size!(84),
            "88" => size!(88),
            "90" => size!(90),
            "96" => size!(96),
            "99" => size!(99),
            "105" => size!(105),
            "108" => size!(108),
            "110" => size!(110),
            "112" => size!(112),
            "120" => size!(120),
            "121" => size!(121),
            "126" => size!(126),
            "128" => size!(128),
            "132" => size!(132),
            "135" => size!(135),
            "140" => size!(140),
            "144" => size!(144),
            "150" => size!(150),
            "160" => size!(160),
            "162" => size!(162),
            "165" => size!(165),
            "168" => size!(168),
            "176" => size!(176),
            "180" => size!(180),
            "192" => size!(192),
            "198" => size!(198),
            "200" => size!(200),
            _ => panic!("unexpected extra size {n}"),
        }
    }
}
