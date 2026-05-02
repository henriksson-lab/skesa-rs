#!/usr/bin/env python3
"""Generate deterministic synthetic SKESA benchmark reads.

The fixtures are synthetic and are intended for local performance smoke tests,
not as substitutes for real bacterial isolate, paired-end, high-error, or
high-repeat benchmark datasets. The default profile preserves the original
synthetic-medium fixture.
"""
from __future__ import annotations

import argparse
from pathlib import Path

BASES = "ACGT"
MASK64 = (1 << 64) - 1


def next_state(state: int) -> int:
    return (state * 6364136223846793005 + 1442695040888963407) & MASK64


def build_genome(length: int, seed: int, profile: str) -> str:
    state = seed
    genome: list[str] = []
    for _ in range(length):
        state = next_state(state)
        genome.append(BASES[(state >> 62) & 3])

    motifs = [
        (1500, "ACGTTGCATGTCAGTACCGATGCTAGGCTAAC"),
        (5000, "TTGACCGATACCGTTAGGCTAACCGTATGC"),
        (9000, "GATCGTACCTAGGCATCGTAGCTAACGTTA"),
    ]
    for pos, motif in motifs:
        if pos + len(motif) <= length:
            genome[pos : pos + len(motif)] = list(motif)

    if profile == "high-repeat":
        repeat = "ACGTTGCATGTCAGTACCGATGCTAGGCTAAC" * 40
        start = min(2200, max(0, length - len(repeat)))
        if start + len(repeat) <= length:
            genome[start : start + len(repeat)] = list(repeat)
    return "".join(genome)


def profile_error_settings(profile: str) -> tuple[int, int]:
    if profile == "high-error":
        return 3, 4
    return 19, 1


def write_reads(path: Path, genome: str, seed: int, read_count: int, read_len: int, profile: str) -> None:
    state = seed ^ 0x9E3779B97F4A7C15
    error_period, errors_per_read = profile_error_settings(profile)
    with path.open("w") as out:
        for idx in range(read_count):
            state = next_state(state)
            start = state % (len(genome) - read_len)
            read = list(genome[start : start + read_len])
            if error_period > 0 and idx % error_period == 0:
                for _ in range(errors_per_read):
                    state = next_state(state)
                    pos = state % read_len
                    old = read[pos]
                    choices = [base for base in BASES if base != old]
                    state = next_state(state)
                    read[pos] = choices[state % len(choices)]
            out.write(f">r{idx}\n{''.join(read)}\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, help="Output FASTA path")
    parser.add_argument(
        "--profile",
        choices=["medium", "high-error", "high-repeat"],
        default="medium",
        help="Synthetic benchmark profile to generate",
    )
    parser.add_argument("--genome-length", type=int, default=12000)
    parser.add_argument("--read-count", type=int, default=700)
    parser.add_argument("--read-len", type=int, default=150)
    parser.add_argument("--seed", type=lambda value: int(value, 0), default=0x5EED1234ABCDEF)
    args = parser.parse_args()

    if args.genome_length <= args.read_len:
        parser.error("--genome-length must be greater than --read-len")
    if args.read_count <= 0 or args.read_len <= 0:
        parser.error("--read-count and --read-len must be positive")

    genome = build_genome(args.genome_length, args.seed, args.profile)
    write_reads(Path(args.output), genome, args.seed, args.read_count, args.read_len, args.profile)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
