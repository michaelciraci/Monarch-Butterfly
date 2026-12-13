use monarch_butterfly::*;
use num_complex::Complex;
// RustFFT 6.4.1's AVX Butterfly12 uses an 8-byte load on a 4-byte-aligned
// f32 pair under Miri. Keep Monarch's SIMD enabled and use a scalar reference.
#[cfg(all(miri, target_arch = "x86_64", target_feature = "avx"))]
use rustfft::FftPlannerScalar as ReferencePlanner;
#[cfg(not(all(miri, target_arch = "x86_64", target_feature = "avx")))]
use rustfft::FftPlanner as ReferencePlanner;

macro_rules! assert_slice_equal {
    ($lhs:expr,$rhs:expr) => {
        assert_slice_equal!($lhs, $rhs, 0.0001);
    };
    ($lhs:expr,$rhs:expr,$tol:expr) => {
        assert_eq!($lhs.len(), $rhs.len());
        for idx in 0..($lhs.len()) {
            assert!(
                ($lhs[idx].re - $rhs[idx].re).abs() < $tol * (1.0 + $rhs[idx].re.abs()),
                "index {} does not match: ({} - {}).abs() < {}",
                idx,
                $lhs[idx].re,
                $rhs[idx].re,
                $tol
            );
            assert!(
                ($lhs[idx].im - $rhs[idx].im).abs() < $tol * (1.0 + $rhs[idx].im.abs()),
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
            let mut p = ReferencePlanner::new();
            let plan = p.plan_fft_forward($n);
            let mut buf: Vec<_> = (0..$n)
                .map(|i| Complex::<f64>::new(i as f64 + 7.0, (i * i % 31) as f64))
                .collect();
            let mut monarch = [Complex::default(); $n];
            fft::<$n, _>(&buf, &mut monarch);
            plan.process(&mut buf);
            assert_slice_equal!(monarch, buf);

            let mut p = ReferencePlanner::new();
            let plan = p.plan_fft_inverse($n);
            ifft::<$n, _>(&buf, &mut monarch);
            let monarch = monarch
                .map(|value| Complex::new(value.re / $n as f64, value.im / $n as f64));
            plan.process(&mut buf);
            for value in &mut buf {
                value.re /= $n as f64;
                value.im /= $n as f64;
            }
            assert_slice_equal!(monarch, buf);

            // Also check an unscaled inverse with an independent spectrum.
            let mut spectrum: Vec<_> = (0..$n)
                .map(|i| Complex::<f64>::new(i as f64, (i * i % 23) as f64))
                .collect();
            let mut inverse = [Complex::default(); $n];
            ifft::<$n, _>(&spectrum, &mut inverse);
            plan.process(&mut spectrum);
            assert_slice_equal!(inverse, spectrum);

            let mut p = ReferencePlanner::new();
            let plan = p.plan_fft_forward($n);
            let mut buf: Vec<_> = (0..$n)
                .map(|i| Complex::<f32>::new(i as f32 + 7.0, (i * i % 31) as f32))
                .collect();
            let mut monarch = [Complex::default(); $n];
            fft::<$n, _>(&buf, &mut monarch);
            plan.process(&mut buf);
            assert_slice_equal!(monarch, buf, 0.001);

            let mut p = ReferencePlanner::new();
            let plan = p.plan_fft_inverse($n);
            ifft::<$n, _>(&buf, &mut monarch);
            let monarch = monarch
                .map(|value| Complex::new(value.re / $n as f32, value.im / $n as f32));
            plan.process(&mut buf);
            for value in &mut buf {
                value.re /= $n as f32;
                value.im /= $n as f32;
            }
            assert_slice_equal!(monarch, buf, 0.001);
        }
    };
}

