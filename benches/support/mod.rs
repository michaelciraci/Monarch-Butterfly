//! Select const-generic FFT lengths before compilation. Keeping each build
//! to at most 20 sizes bounds compiler memory for both tests and benchmarks.
pub const fn sizes(default: &str) -> ([usize; 20], usize) {
    let spec = match option_env!("FFT_SIZES") {
        Some(s) => s,
        None => default,
    };
    // Even unused slots must be valid const arguments for the FFT.
    let mut lengths = [1; 20];
    let mut count = 0;
    let mut n = 0;
    let mut i = 0;
    while i <= spec.len() {
        if i == spec.len() || spec.as_bytes()[i] == b',' {
            assert!(n > 0, "FFT_SIZES expects positive lengths");
            assert!(count < lengths.len(), "select at most 20 lengths per build");
            lengths[count] = n;
            count += 1;
            n = 0;
        } else {
            let digit = spec.as_bytes()[i];
            assert!(
                digit.is_ascii_digit(),
                "FFT_SIZES expects a comma-separated list"
            );
            n = n * 10 + (digit - b'0') as usize;
            assert!(n <= 65536, "FFT_SIZES exceeds the audit limit of 65536");
        }
        i += 1;
    }
    (lengths, count)
}

macro_rules! for_sizes {
    ($default:literal, $run:ident $(, $arg:expr)*) => {{
        const SELECTION: ([usize; 20], usize) = support::sizes($default);
        macro_rules! at {
            ($i:literal) => {
                if $i < SELECTION.1 {
                    $run::<{ SELECTION.0[$i] }>($($arg),*);
                }
            };
        }
        at!(0); at!(1); at!(2); at!(3); at!(4);
        at!(5); at!(6); at!(7); at!(8); at!(9);
        at!(10); at!(11); at!(12); at!(13); at!(14);
        at!(15); at!(16); at!(17); at!(18); at!(19);
    }};
}
pub(crate) use for_sizes;
