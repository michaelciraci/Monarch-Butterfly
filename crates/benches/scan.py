#!/usr/bin/env python3
"""Fast, sharded Monarch performance scan and per-case baseline comparison."""

import argparse
import csv
import io
import json
import os
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parent
MANIFEST = ROOT / "Cargo.toml"
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
if not TARGET.is_absolute():
    TARGET = ROOT / TARGET
SCHEMA = 1
PRECISIONS = ("f32", "f64")
DIRECTIONS = ("forward", "inverse")


def sizes_from_spec(spec):
    sizes = set()
    for item in spec.split(","):
        if "-" in item:
            low, high = (int(value) for value in item.split("-", 1))
            if low > high:
                raise ValueError(f"invalid size range: {item}")
            sizes.update(range(low, high + 1))
        else:
            sizes.add(int(item))
    if not sizes or min(sizes) < 1 or max(sizes) > 200:
        raise ValueError("sizes must be within 1..200")
    return sorted(sizes)


def command_output(command):
    return subprocess.check_output(command, cwd=ROOT, text=True).strip()


def key(row):
    return (int(row["size"]), row["precision"], row["direction"])


def run(args):
    if args.output.exists() and not args.overwrite:
        raise ValueError(f"{args.output} already exists; use --overwrite to replace it")
    sizes = sizes_from_spec(args.sizes)
    selected = set(sizes)
    results = []
    for low in range(1, 201, 20):
        high = low + 19
        chunk = sorted(size for size in selected if low <= size <= high)
        if not chunk:
            continue
        name = f"scan_{low:03d}_{high:03d}"
        print(f"Building and scanning {low}..{high}", file=sys.stderr)
        subprocess.run(
            [
                "cargo",
                "build",
                "--manifest-path",
                str(MANIFEST),
                "--release",
                "--features",
                "perf-scan",
                "--bin",
                name,
                "--jobs",
                "1",
            ],
            cwd=ROOT,
            check=True,
        )
        executable = TARGET / "release" / (name + (".exe" if sys.platform == "win32" else ""))
        output = command_output(
            [str(executable), ",".join(map(str, chunk)), str(args.budget_ms), str(args.rounds)]
        )
        for row in csv.DictReader(io.StringIO(output)):
            results.append(
                {
                    "size": int(row["size"]),
                    "precision": row["precision"],
                    "direction": row["direction"],
                    "ns_per_transform": float(row["ns_per_transform"]),
                }
            )

    expected = {(n, precision, direction) for n in sizes for precision in PRECISIONS for direction in DIRECTIONS}
    actual = {key(row) for row in results}
    if actual != expected or len(results) != len(expected):
        raise RuntimeError(f"missing or duplicate scan cases: {sorted(expected - actual)}")

    document = {
        "schema": SCHEMA,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "revision": command_output(["git", "rev-parse", "HEAD"]),
        "environment": {
            "platform": platform.platform(),
            "machine": platform.machine(),
            "rustc": command_output(["rustc", "--version", "--verbose"]),
            "profile": "release",
            "budget_ms": args.budget_ms,
            "rounds": args.rounds,
        },
        "results": sorted(results, key=key),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(document, indent=2) + "\n")
    print(f"Saved {len(results)} cases to {args.output}")


def compare(args):
    baseline = json.loads(args.baseline.read_text())
    current = json.loads(args.current.read_text())
    if baseline["schema"] != SCHEMA or current["schema"] != SCHEMA:
        raise ValueError("incompatible scan result schema")
    if baseline["environment"] != current["environment"]:
        raise ValueError("host, toolchain, or scan settings differ; rerun with matching settings")
    before = {key(row): row["ns_per_transform"] for row in baseline["results"]}
    after = {key(row): row["ns_per_transform"] for row in current["results"]}
    if args.sizes:
        selected = set(sizes_from_spec(args.sizes))
        before = {case: value for case, value in before.items() if case[0] in selected}
        after = {case: value for case, value in after.items() if case[0] in selected}
    if before.keys() != after.keys():
        raise ValueError("size/precision/direction sets differ; rerun with matching --sizes")
    if not before:
        raise ValueError("no matching cases")

    changes = sorted(
        ((after[case] / before[case] - 1.0) * 100.0, case, before[case], after[case])
        for case in before
    )
    suspect = [entry for entry in changes if entry[0] >= args.threshold]
    print(f"Compared {len(changes)} cases; threshold: +{args.threshold:g}%")
    print(f"Suspected slowdowns: {len(suspect)}")
    for percent, (size, precision, direction), old_ns, new_ns in reversed(suspect):
        print(
            f"  {size:3d} {precision:3s} {direction:7s} "
            f"{old_ns:9.2f} -> {new_ns:9.2f} ns  ({percent:+.1f}%)"
        )
    if suspect:
        print("Rerun flagged cases with Criterion before accepting or rejecting the change.")
        return 1
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    scan = commands.add_parser("run", help="build shards and save measurements")
    scan.add_argument("--sizes", default="1-200", help="e.g. 31,62,81,93,124 or 1-200")
    scan.add_argument("--budget-ms", type=int, default=3, help="time budget per case per round")
    scan.add_argument("--rounds", type=int, default=3)
    scan.add_argument("--output", type=Path, required=True)
    scan.add_argument("--overwrite", action="store_true", help="replace an existing result file")
    diff = commands.add_parser("compare", help="compare two saved scans")
    diff.add_argument("baseline", type=Path)
    diff.add_argument("current", type=Path)
    diff.add_argument("--threshold", type=float, default=8.0, help="flag slower cases at or above this percent")
    diff.add_argument("--sizes", help="compare only these sizes, including a partial rerun")
    args = parser.parse_args()
    try:
        if args.command == "run":
            if args.budget_ms < 1 or args.rounds < 1:
                raise ValueError("budget and rounds must be positive")
            run(args)
            return 0
        if args.threshold <= 0:
            raise ValueError("threshold must be positive")
        return compare(args)
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        parser.exit(2, f"scan: {error}\n")


if __name__ == "__main__":
    sys.exit(main())
