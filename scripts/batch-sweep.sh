#!/usr/bin/env bash
# Compare vectorization across transforms with the public batched API.
set -euo pipefail
cd "$(dirname "$0")/.."
backend=${1:-native}
out=${2:-target/batch-sweep/$backend}
export TRIALS=${TRIALS:-7} SAMPLE_US=${SAMPLE_US:-1000}
[[ $TRIALS =~ ^[1-9][0-9]*$ && $SAMPLE_US =~ ^[1-9][0-9]*$ ]] || exit 2
mkdir -p "$out"
rustc --print cfg -C target-cpu=native > "$out/host.cfg"
case "$backend" in
    native) flags=(-C target-cpu=native) ;;
    avx2|avx512f)
        grep -qx "target_feature=\"$backend\"" "$out/host.cfg" || {
            echo "CPU does not support $backend" >&2; exit 1;
        }
        flags=(-C target-cpu=x86-64-v3)
        if [[ $backend == avx512f ]]; then flags+=(-C target-feature=+avx512f); fi ;;
    *) echo "Usage: $0 [native|avx2|avx512f] [output-directory]" >&2; exit 2 ;;
esac
{
    git rev-parse HEAD
    rustc -vV
    echo "${flags[*]} trials=$TRIALS sample_us=$SAMPLE_US"
    rustc --print cfg "${flags[@]}"
} > "$out/compiler.txt"
export RUSTFLAGS="${flags[*]} --cfg batch_sweep"
cargo test --release --lib measure_batch_sweep -- --ignored --nocapture |
    tee "$out/run.log" | grep '^batch,' > "$out/timings.csv"
python3 scripts/batch-summary.py "$out" "$TRIALS" | tee "$out/summary.md"
