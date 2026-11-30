#!/usr/bin/env python3
"""Summarize per-virus terminal damage from a final EsViritu BAM."""

from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path
import subprocess

from densovirus_sra.authenticity import read_fasta
from densovirus_sra.viral_damage import analyze_viral_sam, write_damage_outputs


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_assembly_map(path: Path) -> dict[str, str]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if not rows.fieldnames or not {"Accession", "Assembly"} <= set(rows.fieldnames):
            raise ValueError("metadata must contain Accession and Assembly columns")
        mapping = {row["Accession"]: row["Assembly"] for row in rows}
    if not mapping or any(not key or not value for key, value in mapping.items()):
        raise ValueError("metadata contains empty accession or assembly")
    return mapping


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--metadata", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--layout", choices=("SE", "PE"), required=True)
    parser.add_argument(
        "--screen", choices=("raw", "coordinate_deduplicated"), required=True
    )
    parser.add_argument("--minimum-mapq", type=int, default=20)
    parser.add_argument("--minimum-baseq", type=int, default=20)
    parser.add_argument("--terminal-positions", type=int, default=10)
    parser.add_argument("--expected-reference-sha256")
    args = parser.parse_args()

    if args.expected_reference_sha256:
        observed = sha256_file(args.reference)
        if observed != args.expected_reference_sha256:
            raise ValueError(
                f"reference SHA-256 mismatch: expected {args.expected_reference_sha256}, "
                f"observed {observed}"
            )
    if not Path(f"{args.bam}.bai").is_file():
        raise ValueError(f"missing BAM index: {args.bam}.bai")
    references = read_fasta(args.reference)
    assembly_map = read_assembly_map(args.metadata)
    command = ["samtools", "view", "-h", str(args.bam)]
    process = subprocess.Popen(command, stdout=subprocess.PIPE, text=True)
    assert process.stdout is not None
    try:
        summary = analyze_viral_sam(
            process.stdout,
            references,
            assembly_map,
            layout=args.layout,
            screen=args.screen,
            min_mapq=args.minimum_mapq,
            min_baseq=args.minimum_baseq,
            terminal_positions=args.terminal_positions,
        )
    finally:
        process.stdout.close()
    return_code = process.wait()
    if return_code:
        raise subprocess.CalledProcessError(return_code, command)
    write_damage_outputs(summary, args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
