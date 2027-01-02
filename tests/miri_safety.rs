//! Runs each algorithm once, so that Miri can check the unsafe code.
//! The other tests check the results.
#![cfg(miri)]

use monarch_butterfly::{Complex, FftScalar, fft, ifft};

fn run<const N: usize>() {
    run_scalar::<N, f32>();
    run_scalar::<N, f64>();
}

fn run_scalar<const N: usize, T: FftScalar>() {
    let input = [Complex::new(T::one(), T::zero()); N];
    let mut output = input;
    fft::<N, T>(&input, &mut output);
    ifft::<N, T>(&input, &mut output);
}

#[test]
fn butterfly() {
    run::<4>();
}

#[test]
fn broadcast() {
    run::<9>();
}

#[test]
fn two_pass() {
    run::<8>();
    run::<35>();
    run::<96>();
}

#[test]
fn cyclic() {
    run::<47>();
}

#[test]
fn rader() {
    run::<53>();
}

#[test]
fn padded_rader() {
    run::<167>();
}

// The staged tests in src cover more.
#[test]
fn staged() {
    run::<93>();
    run::<148>();
}

#[test]
fn staged_padded_rader() {
    run::<359>();
}
