//! Writes a call to `run` for each length in FFT_SIZES.
use std::{env, fs};

fn main() {
    println!("cargo:rerun-if-env-changed=FFT_SIZES");
    let sizes = env::var("FFT_SIZES").unwrap_or("8,21,33,64,192".into());
    let calls: String = sizes.split(',').map(|n| format!("run::<{n}>();")).collect();
    let file = env::var("OUT_DIR").unwrap() + "/run_sizes.rs";
    fs::write(file, format!("{{ {calls} }}")).unwrap();
}
