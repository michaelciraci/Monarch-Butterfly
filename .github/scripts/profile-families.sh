#!/usr/bin/env bash
set -euo pipefail
binary=$1
size=$2
output=$3
seconds=${PROFILE_SECONDS:-5}
mkdir -p "$output"
{
  echo "revision: $(git rev-parse HEAD)"
  echo "dirty_checkout: $(test -z "$(git status --porcelain)" && echo false || echo true)"
  echo "size: $size"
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
cp "$binary" "$output/profile-binary"
binary=$output/profile-binary
if command -v objdump >/dev/null; then
  objdump -d -C "$binary" > "$output/disassembly.txt" 2> "$output/disassembly.log" || \
    echo 'Disassembly failed; see disassembly.log' >&2
else
  echo 'objdump executable not found' > "$output/disassembly.log"
fi
for precision in f32 f64; do
  for engine in monarch rustfft-auto rustfft-sse; do
    prefix=$output/$engine-$precision
    sampling=unavailable
    if command -v perf >/dev/null; then
      if perf record -e cpu-clock:u -F 199 --call-graph dwarf,8192 \
          -o "$prefix.perf.data" -- "$binary" "$size" "$engine" "$precision" "$seconds" \
          > "$prefix.measurement.txt" 2> "$prefix.perf.log"; then
        sampling=unprivileged
      elif command -v sudo >/dev/null; then
        rm -f "$prefix.perf.data"
        echo 'Retrying with sudo perf:' >> "$prefix.perf.log"
        if sudo -n perf record -e cpu-clock:u -F 199 --call-graph dwarf,8192 \
            -o "$prefix.perf.data" -- "$binary" "$size" "$engine" "$precision" "$seconds" \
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
        > "$prefix.self.txt" 2> "$prefix.self.log" || echo 'self report failed; see self.log' >> "$prefix.status.txt"
      perf report -i "$prefix.perf.data" --stdio --children --percent-limit 0.5 \
        > "$prefix.inclusive.txt" 2> "$prefix.inclusive.log" || echo 'inclusive report failed; see inclusive.log' >> "$prefix.status.txt"
    else
      echo 'sampling unavailable or failed; see perf.log' > "$prefix.status.txt"
      rm -f "$prefix.perf.data"
      "$binary" "$size" "$engine" "$precision" "$seconds" > "$prefix.measurement.txt"
    fi
    cat "$prefix.measurement.txt"
    printf '%s %s: ' "$engine" "$precision"
    cat "$prefix.status.txt"
  done
done
