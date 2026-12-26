//! Turns a length into a constant that can be used in const arguments.

/// Evaluates `$body` with `$P` defined as a constant equal to `$value`.
///
/// Stable Rust rejects `{ N - 1 }` as a const argument if N is a generic
/// parameter, even through an associated const. It accepts `{ P - 1 }` for a
/// constant P with a literal value, so this has one `match` arm per literal:
///
/// ```ignore
/// const { with_const!(N, P => convolve::<N, { P - 1 }>) }
/// ```
///
/// Use it in a const block or const fn that returns a function pointer. Then
/// only the chosen function is compiled. The literals are the lengths of all
/// butterflies and every prime up to `MAX_LEN`. Other values panic.
macro_rules! with_const {
    ($value:expr, $P:ident => $body:expr) => {
        $crate::with_const::with_const!(@arms $value, $P => $body,
            2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 23 24 25 28 29 31
            37 41 43 47 53 59 61 67 71 73 79 83 89 97 101 103 107 109 113 127 131
            137 139 149 151 157 163 167 173 179 181 191 193 197 199)
    };
    (@arms $value:expr, $P:ident => $body:expr, $($literal:literal)*) => {
        match $value {
            $($literal => {
                const $P: usize = $literal;
                $body
            })*
            _ => panic!("not a length in with_const!"),
        }
    };
}
pub(crate) use with_const;

#[test]
fn covers_butterflies_and_primes() {
    const fn literal(n: usize) -> usize {
        with_const!(n, P => P)
    }
    for n in 2..=crate::MAX_LEN {
        if crate::butterflies::has_butterfly(n) || crate::factors::is_prime(n) {
            assert_eq!(literal(n), n);
        }
    }
}
