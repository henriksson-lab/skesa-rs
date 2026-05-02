#!/usr/bin/env python3
"""Run a C++ fixture command and record reproducibility metadata.

Example:
    tools/generate_fixture.py \
      --input tests/data/small_test.fasta \
      --output tests/data/expected_hist.txt \
      --metadata tests/data/expected_hist.meta.json \
      --build-flags "g++ -O2 -DNO_NGS" \
      -- SKESA/kmercounter --reads tests/data/small_test.fasta --hist tests/data/expected_hist.txt
"""

from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import os
import platform
import subprocess
import sys
from pathlib import Path
from typing import Iterable


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def file_record(path: Path) -> dict[str, object]:
    return {
        "path": str(path),
        "exists": path.exists(),
        "size": path.stat().st_size if path.exists() else None,
        "sha256": sha256_file(path) if path.exists() and path.is_file() else None,
    }


def records(paths: Iterable[str]) -> list[dict[str, object]]:
    return [file_record(Path(p)) for p in paths]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run a fixture command and write metadata with commands and checksums."
    )
    parser.add_argument("--input", action="append", default=[], help="Input file to checksum. Repeatable.")
    parser.add_argument("--output", action="append", default=[], help="Output file to checksum after the command. Repeatable.")
    parser.add_argument("--metadata", required=True, help="Metadata JSON file to write.")
    parser.add_argument("--build-flags", default="", help="C++ binary build command or flags used for this fixture.")
    parser.add_argument("--cwd", default=".", help="Working directory for the command and metadata paths.")
    parser.add_argument("command", nargs=argparse.REMAINDER, help="Command to run after --.")
    args = parser.parse_args()
    if args.command and args.command[0] == "--":
        args.command = args.command[1:]
    if not args.command:
        parser.error("missing fixture command after --")
    return args


def main() -> int:
    args = parse_args()
    cwd = Path(args.cwd).resolve()
    metadata_path = Path(args.metadata)
    if not metadata_path.is_absolute():
        metadata_path = cwd / metadata_path
    metadata_path.parent.mkdir(parents=True, exist_ok=True)

    before_inputs = records(str(cwd / p) if not Path(p).is_absolute() else p for p in args.input)

    env = os.environ.copy()
    result = subprocess.run(args.command, cwd=cwd, text=True, capture_output=True)

    after_outputs = records(str(cwd / p) if not Path(p).is_absolute() else p for p in args.output)
    meta = {
        "date_utc": _dt.datetime.now(_dt.UTC).isoformat(),
        "platform": {
            "system": platform.system(),
            "release": platform.release(),
            "machine": platform.machine(),
            "python": platform.python_version(),
        },
        "cwd": str(cwd),
        "command": args.command,
        "command_string": subprocess.list2cmdline(args.command),
        "build_flags": args.build_flags,
        "inputs": before_inputs,
        "outputs": after_outputs,
        "returncode": result.returncode,
        "stdout_sha256": hashlib.sha256(result.stdout.encode()).hexdigest(),
        "stderr_sha256": hashlib.sha256(result.stderr.encode()).hexdigest(),
        "stdout": result.stdout,
        "stderr": result.stderr,
    }
    metadata_path.write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")

    if result.stdout:
        sys.stdout.write(result.stdout)
    if result.stderr:
        sys.stderr.write(result.stderr)
    return result.returncode


if __name__ == "__main__":
    raise SystemExit(main())
