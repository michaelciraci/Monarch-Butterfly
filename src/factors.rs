//! Prime factors, and generators for Rader's algorithm.

/// An index checked at compile time, so that arrays of N need no bounds checks.
#[derive(Copy, Clone)]
pub(crate) struct Below<const N: usize>(usize);

impl<const N: usize> Below<N> {
    pub(crate) const fn new(index: usize) -> Self {
        assert!(index < N);
        Self(index)
    }

    #[inline(always)]
    pub(crate) const fn get(self) -> usize {
        // SAFETY: Only `new` makes these.
        unsafe { core::hint::assert_unchecked(self.0 < N) }
        self.0
    }
}

/// Sum of prime factors, counting repetitions.
pub(crate) const fn radix_sum(mut n: usize) -> usize {
    let mut sum = 0;
    while n > 1 {
        let factor = smallest_factor(n);
        sum += factor;
        n /= factor;
    }
    sum
}

pub(crate) const fn smallest_factor(n: usize) -> usize {
    if n.is_multiple_of(2) {
        return 2;
    }
    let mut d = 3;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return d;
        }
        d += 2;
    }
    n
}

/// The largest prime factor, or `n` itself below 2.
pub(crate) const fn largest_factor(mut n: usize) -> usize {
    let mut factor = n;
    while n > 1 {
        factor = smallest_factor(n);
        n /= factor;
    }
    factor
}

pub(crate) const fn is_prime(n: usize) -> bool {
    n >= 2 && smallest_factor(n) == n
}

const fn power(base: usize, mut exponent: usize, modulus: usize) -> usize {
    let (mut result, mut base) = (1, base as u64);
    let m = modulus as u64;
    while exponent > 0 {
        if exponent % 2 == 1 {
            result = result * base % m;
        }
        base = base * base % m;
        exponent /= 2;
    }
    result as usize
}

// The smallest generator of the nonzero residues modulo p.
pub(crate) const fn generator(p: usize) -> usize {
    let mut g = 2;
    'next: loop {
        let mut rest = p - 1;
        while rest > 1 {
            let f = smallest_factor(rest);
            if power(g, (p - 1) / f, p) == 1 {
                g += 1;
                continue 'next;
            }
            rest /= f;
        }
        return g;
    }
}
