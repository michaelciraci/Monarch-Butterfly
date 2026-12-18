//! Process one column per call when a vector holds one complex value.
//! Row operations are lane independent. Splatting the input and using only
//! lane zero lets LLVM discard the other lanes of the shared butterflies.
use super::{butterfly, radix, Complex, FftRoots, Row};

// Four columns need four registers per row when each vector holds one
// complex value. Estimate pressure from the two pass dimensions, keeping
// short first passes tiled so they can use the packed transpose.
pub(super) const fn preferred(n: usize, lanes: usize) -> bool {
    if lanes != 2 || cfg!(feature = "planner-audit-four") {
        return false;
    }
    let Some(height) = radix(n) else { return false };
    let width = n / height;
    if height <= 4 {
        return false;
    }
    cfg!(feature = "planner-audit-columns") || height > 8 || width > 16
}

#[inline(always)]
pub(super) fn apply<
    T: FftRoots<N>,
    const N: usize,
    const INVERSE: bool,
    const HEIGHT: usize,
    const WIDTH: usize,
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
        for (i, value) in bins.into_iter().enumerate() {
            output[i * HEIGHT + bin] = value.0[0];
        }
    }
}

#[test]
fn column_schedule_tracks_vector_width() {
    for n in 1..=crate::MAX_LEN {
        assert!(!preferred(n, 4) && !preferred(n, 8));
        if preferred(n, 2) {
            let h = radix(n).unwrap();
            assert!(h > 4 && !cfg!(feature = "planner-audit-four"));
        }
    }
    assert!(!preferred(4 * 17, 2));
    assert_eq!(preferred(10 * 17, 2), !cfg!(feature = "planner-audit-four"));
    assert_eq!(
        preferred(7 * 11, 2),
        cfg!(feature = "planner-audit-columns") && !cfg!(feature = "planner-audit-four")
    );
}
