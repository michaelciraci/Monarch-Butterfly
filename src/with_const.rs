/// Turns a computed number into a const argument, which stable Rust rejects if it
/// depends on a generic N:
///
/// ```ignore
/// convolve::<{ N - 1 }>()                          // error
/// with_const!(const P = N; convolve::<{ P - 1 }>)  // expands to:
/// match N {
///     2 => { const P: usize = 2; convolve::<{ P - 1 }> }
///     3 => { const P: usize = 3; convolve::<{ P - 1 }> }
///     // ...
/// }
/// ```
///
/// `const P = N, one of [2 4 8]` replaces the default list of literals.
///
/// Use this in a const context, so that only the chosen function is compiled.
macro_rules! with_const {
    // The literals are the lengths of the butterflies and the primes up to `MAX_TUNED_LEN`.
    (const $NAME:ident = $value:expr; $body:expr) => {
        $crate::with_const::with_const!(const $NAME = $value, one of [
            2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 23 24 25 28 29 31
            37 41 43 47 53 59 61 67 71 73 79 83 89 97 101 103 107 109 113 127 131
            137 139 149 151 157 163 167 173 179 181 191 193 197 199
        ]; $body)
    };
    (const $NAME:ident = $value:expr, one of [$($literal:literal)*]; $body:expr) => {
        match $value {
            $($literal => {
                const $NAME: usize = $literal;
                $body
            })*
            _ => panic!("with_const! has no such literal"),
        }
    };
}
pub(crate) use with_const;

#[cfg(test)]
mod tests {
    #[test]
    fn covers_butterflies_and_primes() {
        const fn literal(n: usize) -> usize {
            with_const!(const P = n; P)
        }
        for n in 2..=crate::MAX_TUNED_LEN {
            if crate::butterflies::has_butterfly(n) || crate::factors::is_prime(n) {
                assert_eq!(literal(n), n);
            }
        }
    }
}
