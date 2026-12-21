//! Process one column per call when a vector holds one complex value.
//! Row operations are lane independent. Splatting the input and using only
//! lane zero lets LLVM discard the other lanes of the shared butterflies.
use super::{butterfly, radix, Complex, FftRoots, Row};

pub(super) const fn unroll_stores(n: usize, lanes: usize) -> bool {
    crate::planner::sse2_rader_columns(n, lanes)
        || cfg!(all(
            target_arch = "x86_64",
            feature = "planner-audit-columns"
        ))
}

// Four columns need four registers per row when each vector holds one
// complex value. Estimate pressure from the two pass dimensions, keeping
// short first passes tiled so they can use the packed transpose.
pub(super) const fn preferred(n: usize, lanes: usize, rader_inner: bool) -> bool {
    if !rader_inner && cfg!(feature = "planner-audit-four") {
        return false;
    }
    if !rader_inner && cfg!(feature = "planner-audit-single") {
        return radix(n).is_some();
    }
    if lanes != 2 {
        return false;
    }
    let Some(height) = radix(n) else { return false };
    let width = n / height;
    // Native tiles have first refusal. For standalone SSE2 f64 transforms,
    // avoid spilling four columns while retaining Good-Thomas permutations.
    // Inside Rader the same switch can slow the enclosing convolution.
    if cfg!(target_arch = "x86_64")
        && (!rader_inner || unroll_stores(n, lanes))
        && height >= 3
        && !super::use_coprime(height, width, lanes)
    {
        return true;
    }
    if height <= 4 {
        return false;
    }
    height > 8 || width > 16
}

#[inline(always)]
pub(super) fn apply<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const HEIGHT: usize,
    const WIDTH: usize,
    const UNROLL_STORES: bool,
>(
    input: &[Complex<T>; N],
    output: &mut [Complex<T>; N],
) {
    let roots = &const {
        let mut table = T::VALUES;
        let mut i = 0;
        while i < N {
            table[i] = T::VALUES[(i / HEIGHT) * (i % HEIGHT)];
            i += 1;
        }
        table
    };
    for column in 0..WIDTH {
        let bins = butterfly::<_, N, INVERSE, HEIGHT, _>(|i| Row([input[i * WIDTH + column]; 4]));
        for (i, bin) in bins.into_iter().enumerate() {
            let index = column * HEIGHT + i;
            let value = if i == 0 {
                bin
            } else {
                let w = roots[index];
                bin.mul_roots([if INVERSE { w } else { w.conj() }; 4])
            };
            output[index] = value.0[0];
        }
    }
    // Each complete strided transform is read before writing its bins back
    // to disjoint residues modulo HEIGHT.
    for bin in 0..HEIGHT {
        let bins = butterfly::<_, N, INVERSE, WIDTH, _>(|i| Row([output[i * HEIGHT + bin]; 4]));
        // In Rader, LLVM can copy the full Row array and gather/scatter
        // lane zero. Expose the fixed offsets for these inner transforms.
        if UNROLL_STORES {
            super::unrolled::<_, WIDTH>(|i| {
                output[i * HEIGHT + bin] = bins[i].0[0];
            });
        } else {
            for (i, value) in bins.into_iter().enumerate() {
                output[i * HEIGHT + bin] = value.0[0];
            }
        }
    }
}

#[test]
fn column_schedule_tracks_vector_width() {
    for rader_inner in [false, true] {
        if !rader_inner
            && cfg!(any(
                feature = "planner-audit-four",
                feature = "planner-audit-single"
            ))
        {
            for n in 1..=crate::MAX_LEN {
                assert_eq!(
                    preferred(n, 2, false),
                    !cfg!(feature = "planner-audit-four") && radix(n).is_some()
                );
                assert_eq!(preferred(n, 4, false), preferred(n, 2, false));
            }
            continue;
        }
        let standalone_schedule = cfg!(target_arch = "x86_64")
            && (!rader_inner || cfg!(feature = "planner-audit-columns"));
        for n in 1..=crate::MAX_LEN {
            assert!(!preferred(n, 4, rader_inner) && !preferred(n, 8, rader_inner));
            if preferred(n, 2, rader_inner) {
                let h = radix(n).unwrap();
                assert!(
                    h > 4
                        || ((standalone_schedule || crate::planner::sse2_rader_columns(n, 2))
                            && h >= 3
                            && !super::use_coprime(h, n / h, 2))
                );
            }
        }
        // AVX-512 can disable the three-row Good-Thomas permutation even
        // when this test probes a hypothetical two-lane schedule.
        assert_eq!(
            preferred(3 * 5, 2, rader_inner),
            standalone_schedule && !super::use_coprime(3, 5, 2)
        );
        assert!(preferred(10 * 17, 2, rader_inner));
        for n in [27, 68, 77, 112] {
            assert_eq!(preferred(n, 2, rader_inner), standalone_schedule);
        }
    }
}
