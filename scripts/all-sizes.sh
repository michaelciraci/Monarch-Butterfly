#!/usr/bin/env bash
# Benchmarks lengths 1 to 200. Bounds the number of const-generic FFTs compiled at once.
# Usage: scripts/all-sizes.sh [--features fftw]
set -euo pipefail

for ((first = 1; first <= 200; first += 20)); do
    last=$((first + 19))
    echo "# Lengths ${first}-${last}"
    FFT_SIZES=$(seq "$first" "$last" | paste -sd, -) cargo run --release -p benchmarks "$@"
done
