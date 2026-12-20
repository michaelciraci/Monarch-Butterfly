//! Prime factors in ascending order, shared by the planner and kernels.
use crate::MAX_FACTORS;

#[derive(Copy, Clone)]
pub(crate) struct Factorization {
    pub(crate) factors: [usize; MAX_FACTORS],
    pub(crate) len: usize,
}

pub(crate) const fn factorize(mut n: usize) -> Factorization {
    let mut factors = [0; MAX_FACTORS];
    let mut len = 0;
    while n > 1 {
        let factor = smallest_factor(n);
        factors[len] = factor;
        len += 1;
        n /= factor;
    }
    Factorization { factors, len }
}

impl Factorization {
    pub(crate) const fn radix_sum(self) -> usize {
        let mut sum = 0;
        let mut i = 0;
        while i < self.len {
            sum += self.factors[i];
            i += 1;
        }
        sum
    }
}

pub(crate) const fn smallest_factor(n: usize) -> usize {
    if n.is_multiple_of(2) {
        return 2;
    }
    if n.is_multiple_of(3) {
        return 3;
    }
    if n.is_multiple_of(5) {
        return 5;
    }
    let mut d = 7;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return d;
        }
        d += 2;
    }
    n
}

pub(crate) const fn is_prime(n: usize) -> bool {
    n >= 2 && smallest_factor(n) == n
}
