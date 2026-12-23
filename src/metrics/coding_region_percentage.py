#!/usr/bin/env python3
"""Calculate CDS union length / whole FASTA length (including N) * 100."""

import argparse
from collections import defaultdict
import os
from pathlib import Path
import re
import sys
import tempfile
from typing import Union


INVALID_BASE = re.compile(r"[^ACGTRYSWKMBDHVNacgtryswkmbdhvn]")


def fasta_lengths(path: Union[str, Path]) -> dict[str, int]:
    """Validate DNA and return lengths keyed by the first FASTA header token."""
    lengths = {}
    seq_id = None
    header_line = 0
    with open(path, encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                fields = line[1:].split()
                if not fields:
                    raise ValueError(
                        f"{path}:{line_number}: empty FASTA ID in {line!r}"
                    )
                if fields[0] in lengths:
                    raise ValueError(
                        f"{path}:{line_number}: duplicate FASTA ID "
                        f"{fields[0]!r}"
                    )
                if seq_id is not None and lengths[seq_id] == 0:
                    raise ValueError(
                        f"{path}:{header_line}: empty FASTA sequence {seq_id!r}"
                    )
                seq_id = fields[0]
                header_line = line_number
                lengths[seq_id] = 0
            elif seq_id is None:
                raise ValueError(
                    f"{path}:{line_number}: sequence before FASTA header: "
                    f"{line!r}"
                )
            else:
                sequence = "".join(line.split())
                invalid_base = INVALID_BASE.search(sequence)
                if invalid_base:
                    raise ValueError(
                        f"{path}:{line_number}: invalid DNA base "
                        f"{invalid_base.group()!r} in FASTA sequence {seq_id!r}"
                    )
                lengths[seq_id] += len(sequence)
    if seq_id is None:
        raise ValueError(f"{path}: empty FASTA")
    if lengths[seq_id] == 0:
        raise ValueError(
            f"{path}:{header_line}: empty FASTA sequence {seq_id!r}"
        )
    return lengths


def coding_percentage(
    fasta_path: Union[str, Path], gff_path: Union[str, Path]
) -> float:
    """Return CDS union length as a percent of the whole FASTA length.

    Include N and unannotated sequences in the denominator. Empty FASTA
    sequences are rejected by fasta_lengths, so the denominator is positive.
    Convert GFF 1-based inclusive coordinates to 0-based half-open intervals.
    """
    lengths = fasta_lengths(fasta_path)
    intervals = defaultdict(list)
    has_features = False
    with open(gff_path, encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if line.strip() == "##FASTA":
                break
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            location = f"{gff_path}:{line_number}"
            if len(fields) != 9:
                raise ValueError(
                    f"{location}: expected 9 GFF columns, got {len(fields)}"
                )
            has_features = True
            if fields[2] != "CDS":
                continue
            seq_id = fields[0]
            if seq_id not in lengths:
                raise ValueError(
                    f"{location}: CDS sequence ID {seq_id!r} absent from FASTA"
                )
            try:
                if not all(s.isascii() and s.isdecimal() for s in fields[3:5]):
                    raise ValueError("expected ASCII digits")
                start, end = int(fields[3]), int(fields[4])
            except ValueError as exc:
                raise ValueError(
                    f"{location}: CDS coordinates must be ASCII integers, "
                    f"got start={fields[3]!r}, end={fields[4]!r}"
                ) from exc
            if not 1 <= start <= end <= lengths[seq_id]:
                raise ValueError(
                    f"{location}: CDS coordinates start={start}, end={end} "
                    f"outside FASTA sequence {seq_id!r} bounds "
                    f"(1-{lengths[seq_id]})"
                )
            intervals[seq_id].append((start - 1, end))

    if not has_features:
        raise ValueError(f"{gff_path}: no GFF features before annotation end")

    coding_bases = 0
    for ranges in intervals.values():
        merged_start, merged_end = 0, 0
        for start, end in sorted(ranges):
            if start > merged_end:
                coding_bases += merged_end - merged_start
                merged_start, merged_end = start, end
            else:
                merged_end = max(merged_end, end)
        coding_bases += merged_end - merged_start
    return 100 * coding_bases / sum(lengths.values())


def write_atomic(path: Union[str, Path], content: str) -> None:
    """Expose a completed result only after the entire write succeeds."""
    path = Path(path)
    staged = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=path.parent,
            prefix=f".{path.name}.", suffix=".tmp", delete=False,
        ) as handle:
            staged = Path(handle.name)
            handle.write(content)
        os.replace(staged, path)
    finally:
        if staged is not None and staged.exists():
            staged.unlink()


def main() -> int:
    """Calculate the metric and write it to stdout or the requested file."""
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="Example: coding_region_percentage.py genome.fa genomic.gff",
    )
    parser.add_argument(
        "fasta", help="Whole genome FASTA (including unannotated contigs)"
    )
    parser.add_argument(
        "gff", help="GFF annotation matching the FASTA sequence IDs"
    )
    parser.add_argument(
        "--output", type=Path, help="Atomically write result to this .out file"
    )
    args = parser.parse_args()
    try:
        percentage = coding_percentage(args.fasta, args.gff)
        result = f"Coding region percentage: {percentage:.2f}%\n"
        if args.output is None:
            sys.stdout.write(result)
        else:
            write_atomic(args.output, result)
    except (OSError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
