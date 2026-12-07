#!/usr/bin/env bash
set -euo pipefail

# Both binaries are built from the same revision and benchmark harness.
default_binary=$1
alternative_binary=$2
output=$3
seconds=${PROFILE_SECONDS:-5}
mkdir -p "$output"
{
  echo "revision: $(git rev-parse HEAD)"
  echo "dirty_checkout: $(test -z "$(git status --porcelain)" && echo false || echo true)"
  echo "duration_seconds: $seconds"
  echo "RUSTFLAGS: ${RUSTFLAGS:-}"
  echo "CARGO_PROFILE_RELEASE_DEBUG: ${CARGO_PROFILE_RELEASE_DEBUG:-}"
  uname -a
  rustc -Vv
  command -v lscpu >/dev/null && lscpu
  echo 'perf:'
  command -v perf || true
  perf --version 2>&1 || true
  echo 'perf_event_paranoid:'
  cat /proc/sys/kernel/perf_event_paranoid 2>&1 || true
} > "$output/metadata.txt"
cp "$default_binary" "$output/default-binary"
cp "$alternative_binary" "$output/radix3-first-binary"

for precision in f32 f64; do
  for variant in default radix3-first rustfft; do
    binary=$output/default-binary
    engine=monarch
    if [[ $variant == radix3-first ]]; then binary=$output/radix3-first-binary; fi
    if [[ $variant == rustfft ]]; then engine=rustfft; fi
    prefix=$output/$variant-$precision
    # cpu-clock is a software event; :u excludes kernel-space samples.
    sampling=unavailable
    if command -v perf >/dev/null; then
      if perf record -e cpu-clock:u -F 199 --call-graph dwarf,8192 \
          -o "$prefix.perf.data" -- "$binary" "$engine" "$precision" "$seconds" \
          > "$prefix.measurement.txt" 2> "$prefix.perf.log"; then
        sampling=unprivileged
      elif command -v sudo >/dev/null; then
        rm -f "$prefix.perf.data"
        echo 'Retrying with sudo perf:' >> "$prefix.perf.log"
        if sudo -n perf record -e cpu-clock:u -F 199 --call-graph dwarf,8192 \
            -o "$prefix.perf.data" -- "$binary" "$engine" "$precision" "$seconds" \
            > "$prefix.measurement.txt" 2>> "$prefix.perf.log"; then
          sudo -n chown "$(id -u):$(id -g)" "$prefix.perf.data"
          sampling=sudo
        fi
      fi
    else
      echo 'perf executable not found' > "$prefix.perf.log"
    fi
    if [[ $sampling != unavailable ]]; then
      echo "sampled ($sampling)" > "$prefix.status.txt"
      perf report -i "$prefix.perf.data" --stdio --no-children --percent-limit 0.5 \
        > "$prefix.self.txt" 2> "$prefix.self.log" || echo "self report failed; see self.log" >> "$prefix.status.txt"
      perf report -i "$prefix.perf.data" --stdio --children --percent-limit 0.5 \
        > "$prefix.inclusive.txt" 2> "$prefix.inclusive.log" || echo "inclusive report failed; see inclusive.log" >> "$prefix.status.txt"
    else
      echo 'sampling unavailable or failed; see perf.log' > "$prefix.status.txt"
      rm -f "$prefix.perf.data"
      "$binary" "$engine" "$precision" "$seconds" > "$prefix.measurement.txt"
    fi
    cat "$prefix.measurement.txt"
    printf '%s %s: ' "$variant" "$precision"
    cat "$prefix.status.txt"
  done
done
