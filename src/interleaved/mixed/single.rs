//! Process one column per call when a vector holds one complex value.
//! Row operations are lane independent. Splatting the input and using only
//! lane zero lets LLVM discard the other lanes of the shared butterflies.
use super::{
    coprime, eight, first_pass, from_fn, odd, radix, sixteen, unrolled, Complex, FftRoots, Row,
};

// On these large compositions, unrolling four columns spills too many
// intermediates when each complex number needs a whole vector register.
pub(in crate::interleaved) const fn preferred(n: usize, lanes: usize) -> bool {
    if lanes != 2 {
        return false;
    }
    if matches!(n, 162 | 165 | 176 | 180 | 198 | 200) {
        return true;
    }
    // Both directions won every paired trial on the respective backend.
    if !cfg!(feature = "planner-audit-four") {
        if cfg!(target_arch = "x86_64")
            && matches!(n, 145 | 153 | 155 | 161 | 170 | 171 | 187 | 190)
        {
            return true;
        }
        if cfg!(all(
            target_arch = "aarch64",
            any(target_vendor = "apple", target_os = "linux")
        )) && matches!(n, 88 | 96 | 153 | 161 | 170 | 171 | 187 | 190)
        {
            return true;
        }
    }
    // Test narrower tiles only when one vector holds a single complex
    // sample. The first pass has space for at most twelve rows.
    if cfg!(feature = "planner-audit-columns") {
        if let Some(height @ 5..=12) = radix(n) {
            return matches!(n / height, 8 | 17 | 19 | 23 | 29 | 31);
        }
    }
    false
}

#[inline(always)]
pub(in crate::interleaved) fn apply<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let height = const { radix(N) }.unwrap();
    for column in 0..N / height {
        first::<_, N, INVERSE>(input, output, column);
    }
    for bin in 0..height {
        second::<_, N, INVERSE>(output, bin);
    }
}

// Keep the entire butterfly in one small function shared across columns.
#[inline(never)]
fn first<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
    column: usize,
) {
    let height = const { radix(N) }.unwrap();
    let width = N / height;
    assert!(column < width);
    let bins = first_pass::<_, N, INVERSE, 12>(|i| Row([input[i * width + column]; 4]));
    // Store the roots in the same transposed order as the intermediate bins.
    let roots = &const {
        let mut table = T::VALUES;
        if let Some(height) = radix(N) {
            let mut i = 0;
            while i < N {
                table[i] = T::VALUES[(i / height) * (i % height)];
                i += 1;
            }
        }
        table
    };
    let _: [(); 12] = unrolled(
        #[inline(always)]
        |i| {
            if i < height {
                let index = column * height + i;
                let value = if i == 0 {
                    bins[i]
                } else {
                    let w = roots[index];
                    bins[i].mul_roots([if INVERSE { w } else { w.conj() }; 4])
                };
                output[index] = value.0[0];
            }
        },
    );
}

// Read a complete strided transform before writing its bins back to the
// same indices. Later transforms use disjoint residues modulo height.
#[inline(never)]
fn second<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
    output: &mut [Complex<T>; N],
    bin: usize,
) {
    let height = const { radix(N) }.unwrap();
    assert!(bin < height);
    let at = |i: usize| Row([output[i * height + bin]; 4]);
    match N / height {
        8 => store(output, bin, eight::<_, INVERSE>(unrolled(at))),
        17 => store(output, bin, odd::<_, N, INVERSE, 17, 8>(at)),
        19 => store(output, bin, odd::<_, N, INVERSE, 19, 9>(at)),
        23 => store(output, bin, odd::<_, N, INVERSE, 23, 11>(at)),
        29 => store(output, bin, odd::<_, N, INVERSE, 29, 14>(at)),
        31 => store(output, bin, odd::<_, N, INVERSE, 31, 15>(at)),
        15 => store(output, bin, coprime::finish::<_, N, INVERSE, 15>(at)),
        16 => {
            let tiles = from_fn(|i| from_fn(|j| at(4 * i + j)));
            let [even, odd] = sixteen::<_, N, INVERSE>(tiles);
            let _: [(); 8] = unrolled(|i| {
                output[2 * i * height + bin] = even[i].0[0];
                output[(2 * i + 1) * height + bin] = odd[i].0[0];
            });
        }
        18 => store(output, bin, coprime::finish::<_, N, INVERSE, 18>(at)),
        20 => store(output, bin, coprime::finish::<_, N, INVERSE, 20>(at)),
        _ => unreachable!(),
    }
}

#[inline(always)]
fn store<T: Copy, const N: usize, const WIDTH: usize>(
    output: &mut [Complex<T>; N],
    bin: usize,
    bins: [Row<T>; WIDTH],
) {
    let _: [(); WIDTH] = unrolled(|i| output[i * (N / WIDTH) + bin] = bins[i].0[0]);
}

#[test]
fn column_schedule_tracks_vector_width() {
    for n in 1..=200 {
        assert!(!preferred(n, 4) && !preferred(n, 8));
        if preferred(n, 2) {
            let height = radix(n).unwrap();
            assert!(height <= 12);
            assert!(matches!(
                n / height,
                8 | 15 | 16 | 17 | 18 | 19 | 20 | 23 | 29 | 31
            ));
        }
    }
    assert!(preferred(176, 2));
    assert!(!preferred(28, 2));
    let audit = cfg!(feature = "planner-audit-columns");
    let defaults = !cfg!(feature = "planner-audit-four");
    let neon = cfg!(all(
        target_arch = "aarch64",
        any(target_vendor = "apple", target_os = "linux")
    ));
    let x86 = cfg!(target_arch = "x86_64");
    assert_eq!(preferred(56, 2), audit);
    for n in [88, 96] {
        assert_eq!(preferred(n, 2), audit || defaults && neon);
    }
    for n in [145, 155] {
        assert_eq!(preferred(n, 2), audit || defaults && x86);
    }
    for n in [153, 161, 170, 171, 187, 190] {
        assert_eq!(preferred(n, 2), audit || defaults && (neon || x86));
    }
}
