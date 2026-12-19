//! Experimental straight-line schedule emitter. The generated code uses the
//! library's existing SIMD rows, butterflies and compile-time roots.
use std::{env, fmt::Write, fs, path::PathBuf};

fn list(n: usize, f: impl Fn(usize) -> String) -> String {
    (0..n).map(f).collect::<Vec<_>>().join(", ")
}

// Put a short group first so a one-column remainder needs no twiddles.
// Repeat the last valid element in unused lanes. Never cross a row boundary.
fn groups(n: usize) -> impl Iterator<Item = (usize, usize)> {
    let head = (n - 1) % 4 + 1;
    std::iter::once((0, head)).chain((head..n).step_by(4).map(|i| (i, 4)))
}

fn schedule(out: &mut String, h: usize, w: usize) {
    let n = h * w;
    writeln!(out, "if const {{ N == {n} }} {{").unwrap();
    let mut columns = Vec::new();
    for (c, count) in groups(w) {
        let inputs = list(h, |r| {
            let values = list(4, |j| format!("input[{}]", r * w + c + j.min(count - 1)));
            format!("Row([{values}])")
        });
        writeln!(
            out,
            "let x = [{inputs}];
            let y = butterfly::<_, N, INVERSE, {h}, _>(|i| x[i]);"
        )
        .unwrap();
        for r in 0..h {
            let product = if r == 0 || count == 1 {
                String::new()
            } else {
                format!(".twiddle::<N, INVERSE>({r}, {c})")
            };
            writeln!(out, "let a{c}_{r} = y[{r}]{product}.0;").unwrap();
        }
        columns.extend((0..count).map(|j| (c, j)));
    }
    // Encode the transpose in the operands of pass two. Each output group
    // can be stored immediately without assembling an N-element result.
    for start in (0..h).step_by(4) {
        let count = (h - start).min(4);
        let inputs = list(w, |i| {
            let (c, j) = columns[i];
            let values = list(4, |k| format!("a{c}_{}[{j}]", start + k.min(count - 1)));
            format!("Row([{values}])")
        });
        writeln!(
            out,
            "let x = [{inputs}];
            let y = butterfly::<_, N, INVERSE, {w}, _>(|i| x[i]);"
        )
        .unwrap();
        for r in 0..w {
            let index = r * h + start;
            writeln!(
                out,
                "output[{index}..{}].copy_from_slice(&y[{r}].0[..{count}]);",
                index + count
            )
            .unwrap();
        }
    }
    out.push_str("return true;\n}\n");
}

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    if env::var_os("CARGO_FEATURE_PLANNER_AUDIT_GENERATED").is_none() {
        return;
    }
    let reverse = env::var_os("CARGO_FEATURE_PLANNER_AUDIT_REVERSE").is_some();
    let mut code = String::from(
        "#[inline(always)]
        pub(super) fn generated<T: FftRoots<N>, const N: usize, const INVERSE: bool>(
        input: &[Complex<T>; N], output: &mut [Complex<T>; N]) -> bool {\n",
    );
    for (a, b) in [
        (4, 6),
        (3, 9),
        (6, 6),
        (6, 8),
        (6, 9),
        (9, 9),
        (9, 12),
        (9, 15),
        (9, 18),
    ] {
        let (h, w) = if reverse { (b, a) } else { (a, b) };
        schedule(&mut code, h, w);
    }
    code.push_str("false\n}\n");
    fs::write(
        PathBuf::from(env::var_os("OUT_DIR").unwrap()).join("schedules.rs"),
        code,
    )
    .unwrap();
}
