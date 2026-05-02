#!/usr/bin/env python3
"""Run Rust/C++ SKESA fixture outputs through tracehash-compatible rows.

This is a lightweight bridge for parity bugs where direct FASTA diffs are too
coarse. It records one trace row per output surface (contigs/all/hist/stderr),
using the same tab-separated columns consumed by tracehash-compare.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import pathlib
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass

TRACEHASH_ROOT = pathlib.Path("/home/mahogny/github/claude/newhmmer/tracehash")


@dataclass
class RunOutput:
    side: str
    status: int
    contigs: bytes
    all_output: bytes
    hist: bytes
    stderr: bytes
    elapsed_ns: int


def sha64(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()[:16]


def run_skesa(binary: pathlib.Path, side: str, input_path: pathlib.Path, workdir: pathlib.Path, extra: list[str]) -> RunOutput:
    contigs = workdir / f"{side}.contigs.fasta"
    all_output = workdir / f"{side}.all.fasta"
    hist = workdir / f"{side}.hist.txt"
    cmd = [
        str(binary),
        "skesa" if side == "rust" else "",
        "--reads",
        str(input_path),
        "--contigs_out" if side == "cpp" else "--contigs-out",
        str(contigs),
        "--all",
        str(all_output),
        "--hist",
        str(hist),
    ]
    cmd = [part for part in cmd if part]
    cmd.extend(extra)
    start = time.monotonic_ns()
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    elapsed = time.monotonic_ns() - start
    return RunOutput(
        side=side,
        status=proc.returncode,
        contigs=contigs.read_bytes() if contigs.exists() else b"",
        all_output=all_output.read_bytes() if all_output.exists() else b"",
        hist=hist.read_bytes() if hist.exists() else b"",
        stderr=proc.stderr,
        elapsed_ns=elapsed,
    )


def write_trace(path: pathlib.Path, run_id: str, fixture_id: str, output: RunOutput) -> None:
    surfaces = [
        ("skesa_status", str(output.status).encode()),
        ("skesa_contigs", output.contigs),
        ("skesa_all", output.all_output),
        ("skesa_hist", output.hist),
        ("skesa_stderr", output.stderr),
    ]
    with path.open("w", encoding="utf-8") as handle:
        for seq, (name, data) in enumerate(surfaces):
            input_hash = sha64(fixture_id.encode())
            output_hash = sha64(data)
            handle.write(
                f"{run_id}\t{output.side}\t0\t{seq}\t{name}\t{input_hash}\t{output_hash}\t"
                f"{len(fixture_id)}\t{len(data)}\t{output.elapsed_ns}\ttools/tracehash_skesa_fixture.py\t0\n"
            )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rust-bin", type=pathlib.Path, default=pathlib.Path("target/debug/skesa-rs"))
    parser.add_argument("--cpp-bin", type=pathlib.Path, default=pathlib.Path("SKESA/skesa"))
    parser.add_argument("--reads", type=pathlib.Path, required=True)
    parser.add_argument("--workdir", type=pathlib.Path)
    parser.add_argument("--tracehash-root", type=pathlib.Path, default=TRACEHASH_ROOT)
    parser.add_argument("skesa_args", nargs=argparse.REMAINDER, help="Arguments passed after -- to both binaries")
    args = parser.parse_args()

    extra = args.skesa_args
    if extra and extra[0] == "--":
        extra = extra[1:]

    if not args.rust_bin.exists():
        parser.error(f"missing Rust binary: {args.rust_bin}")
    if not args.cpp_bin.exists():
        parser.error(f"missing C++ binary: {args.cpp_bin}")
    compare_manifest = args.tracehash_root / "Cargo.toml"
    if not compare_manifest.exists():
        parser.error(f"missing tracehash Cargo.toml: {compare_manifest}")

    if args.workdir:
        args.workdir.mkdir(parents=True, exist_ok=True)
    tmpdir = pathlib.Path(tempfile.mkdtemp(prefix="skesa_tracehash_", dir=args.workdir))
    fixture_id = " ".join([str(args.reads.resolve()), *extra])
    rust = run_skesa(args.rust_bin, "rust", args.reads, tmpdir, extra)
    cpp = run_skesa(args.cpp_bin, "cpp", args.reads, tmpdir, extra)
    rust_trace = tmpdir / "rust.tsv"
    cpp_trace = tmpdir / "cpp.tsv"
    write_trace(rust_trace, "skesa_fixture", fixture_id, rust)
    write_trace(cpp_trace, "skesa_fixture", fixture_id, cpp)

    print(f"workdir:    {tmpdir}")
    print(f"rust trace: {rust_trace}")
    print(f"cpp trace:  {cpp_trace}")
    env = os.environ.copy()
    env.setdefault("CARGO_TARGET_DIR", "/tmp/tracehash-target")
    compare = subprocess.run(
        [
            "cargo",
            "run",
            "--manifest-path",
            str(compare_manifest),
            "--bin",
            "tracehash-compare",
            "--",
            "--left-label",
            "rust",
            "--right-label",
            "cpp",
            str(rust_trace),
            str(cpp_trace),
        ],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=env,
    )
    sys.stdout.write(compare.stdout)
    sys.stderr.write(compare.stderr)
    return compare.returncode


if __name__ == "__main__":
    raise SystemExit(main())
