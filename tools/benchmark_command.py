#!/usr/bin/env python3
"""Run a command repeatedly and record timing/resource metadata as JSON.

This is intentionally command-agnostic so it can benchmark Rust and bundled C++
SKESA commands with the same wrapper. Use /husky/henriksson/for_claude/skesa for
large temporary inputs/outputs.
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import resource
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path


def run_once(command: list[str]) -> dict[str, object]:
    start_wall = time.perf_counter()
    start_usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    completed = subprocess.run(command, text=True, capture_output=True)
    end_usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    wall_seconds = time.perf_counter() - start_wall
    return {
        "returncode": completed.returncode,
        "wall_seconds": wall_seconds,
        "user_seconds": end_usage.ru_utime - start_usage.ru_utime,
        "system_seconds": end_usage.ru_stime - start_usage.ru_stime,
        "max_rss_kb": end_usage.ru_maxrss,
        "stdout_bytes": len(completed.stdout.encode()),
        "stderr_bytes": len(completed.stderr.encode()),
        "stderr_tail": completed.stderr[-4000:],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, help="JSON output path")
    parser.add_argument("--label", default="", help="Human-readable benchmark label")
    parser.add_argument("--repeat", type=int, default=1, help="Number of repetitions")
    parser.add_argument("command", nargs=argparse.REMAINDER, help="Command after --")
    args = parser.parse_args()

    command = args.command
    if command and command[0] == "--":
        command = command[1:]
    if not command:
        parser.error("missing command to benchmark")
    if args.repeat <= 0:
        parser.error("--repeat must be positive")

    runs = [run_once(command) for _ in range(args.repeat)]
    payload = {
        "label": args.label,
        "date_utc": datetime.now(timezone.utc).isoformat(),
        "platform": platform.platform(),
        "python": platform.python_version(),
        "cwd": os.getcwd(),
        "command": command,
        "repeat": args.repeat,
        "runs": runs,
    }
    Path(args.output).write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return 0 if all(run["returncode"] == 0 for run in runs) else 1


if __name__ == "__main__":
    raise SystemExit(main())
