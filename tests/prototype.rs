use monarch_butterfly::*;
use num_complex::Complex;

macro_rules! assert_slice_equal {
    ($lhs:expr,$rhs:expr) => {
        assert_slice_equal!($lhs, $rhs, 0.0001);
    };
    ($lhs:expr,$rhs:expr,$tol:expr) => {
        assert_eq!($lhs.len(), $rhs.len());
        for idx in 0..($lhs.len()) {
            assert!(
                ($lhs[idx].re - $rhs[idx].re).abs() < $tol,
                "index {} does not match: ({} - {}).abs() < {}",
                idx,
                $lhs[idx].re,
                $rhs[idx].re,
                $tol
            );
            assert!(
                ($lhs[idx].im - $rhs[idx].im).abs() < $tol,
                "index {} does not match: ({} - {}).abs() < {}",
                idx,
                $lhs[idx].im,
                $rhs[idx].im,
                $tol
            );
        }
    };
}

macro_rules! compare_against_rustfft {
    ($test:ident, $n:expr) => {
        #[test]
        fn $test() {
            let mut p = rustfft::FftPlanner::new();
            let plan = p.plan_fft_forward($n);
            let mut buf: Vec<_> = (0..$n)
                .map(|i| Complex::<f64>::new(i as f64 + 7.0, (i * i % 31) as f64))
                .collect();
            let monarch = fft::<$n, _, _>(&buf);
            plan.process(&mut buf);
            assert_slice_equal!(monarch, buf);

            let mut p = rustfft::FftPlanner::new();
            let plan = p.plan_fft_forward($n);
            let mut buf: Vec<_> = (0..$n)
                .map(|i| Complex::<f32>::new(i as f32 + 7.0, (i * i % 31) as f32))
                .collect();
            let monarch = fft::<$n, _, _>(&buf);
            plan.process(&mut buf);
            assert_slice_equal!(monarch, buf);
        }
    };
}

compare_against_rustfft!(forward_1, 1);
compare_against_rustfft!(forward_2, 2);
compare_against_rustfft!(forward_3, 3);
compare_against_rustfft!(forward_4, 4);
compare_against_rustfft!(forward_5, 5);
compare_against_rustfft!(forward_6, 6);
compare_against_rustfft!(forward_7, 7);
compare_against_rustfft!(forward_8, 8);
compare_against_rustfft!(forward_9, 9);
compare_against_rustfft!(forward_10, 10);
compare_against_rustfft!(forward_11, 11);
compare_against_rustfft!(forward_12, 12);
compare_against_rustfft!(forward_13, 13);
compare_against_rustfft!(forward_14, 14);
compare_against_rustfft!(forward_15, 15);
compare_against_rustfft!(forward_17, 17);
compare_against_rustfft!(forward_18, 18);
compare_against_rustfft!(forward_19, 19);
compare_against_rustfft!(forward_20, 20);
compare_against_rustfft!(forward_21, 21);
compare_against_rustfft!(forward_22, 22);
compare_against_rustfft!(forward_23, 23);
compare_against_rustfft!(forward_24, 24);
compare_against_rustfft!(forward_25, 25);
compare_against_rustfft!(forward_26, 26);
compare_against_rustfft!(forward_27, 27);
compare_against_rustfft!(forward_28, 28);
compare_against_rustfft!(forward_29, 29);
compare_against_rustfft!(forward_30, 30);
