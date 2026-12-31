#!/usr/bin/env bash
# Bound the number of const-generic FFTs compiled at once.
set -euo pipefail
case "${1:-}" in
    test)
        # Each batch replaces the last one. Avoid caching ten debug builds.
        export CARGO_PROFILE_TEST_DEBUG=0 CARGO_INCREMENTAL=0
        args=(test --test accuracy)
        ;;
    bench) args=(bench) ;;
    fftw) args=(bench --bench fftw) ;;
    *) echo "Usage: $0 test|bench|fftw" >&2; exit 2 ;;
esac

for ((first = 1; first <= 200; first += 20)); do
    last=$((first + 19))
    echo "Lengths ${first}-${last}"
    FFT_SIZES=$(seq "$first" "$last" | paste -sd, -) cargo "${args[@]}"
done
