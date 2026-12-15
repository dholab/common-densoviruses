#!/usr/bin/env python3
"""Compare two BAM consensus sequences using filtered per-base evidence."""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
from pathlib import Path

from densovirus_sra.authenticity import read_fasta
from densovirus_sra.consensus import compare_alleles, count_sam_alleles


FIELDS = [
    "reference",
    "position",
    "reference_base",
    "sample_a_consensus",
    "sample_a_depth",
    "sample_a_fraction",
    "sample_b_consensus",
    "sample_b_depth",
    "sample_b_fraction",
]


def count_bam(path: Path, references: dict[str, str], mapq: int, baseq: int):
    command = ["samtools", "view", "-h", str(path)]
    process = subprocess.Popen(command, stdout=subprocess.PIPE, text=True)
    assert process.stdout is not None
    try:
        counts = count_sam_alleles(
            process.stdout,
            references,
            min_mapq=mapq,
            min_base_quality=baseq,
        )
    finally:
        process.stdout.close()
    return_code = process.wait()
    if return_code:
        raise subprocess.CalledProcessError(return_code, command)
    return counts


def write_rows(path: Path, rows: list[dict[str, str | int | float]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bam-a", required=True, type=Path)
    parser.add_argument("--bam-b", required=True, type=Path)
    parser.add_argument("--label-a", required=True)
    parser.add_argument("--label-b", required=True)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--minimum-mapq", type=int, default=20)
    parser.add_argument("--minimum-base-quality", type=int, default=30)
    parser.add_argument("--minimum-depth", type=int, default=3)
    parser.add_argument("--minimum-consensus-fraction", type=float, default=0.8)
    args = parser.parse_args()

    references = read_fasta(args.reference)
    sample_a = count_bam(
        args.bam_a, references, args.minimum_mapq, args.minimum_base_quality
    )
    sample_b = count_bam(
        args.bam_b, references, args.minimum_mapq, args.minimum_base_quality
    )
    result = compare_alleles(
        sample_a,
        sample_b,
        references,
        min_depth=args.minimum_depth,
        min_consensus_fraction=args.minimum_consensus_fraction,
    )
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_rows(args.output_dir / "callable-sites.tsv", result.callable_sites)
    write_rows(args.output_dir / "consensus-differences.tsv", result.differences)
    summary = {
        "sample_a": args.label_a,
        "sample_b": args.label_b,
        "filters": {
            "minimum_mapq": args.minimum_mapq,
            "minimum_base_quality": args.minimum_base_quality,
            "minimum_depth_per_sample": args.minimum_depth,
            "minimum_consensus_fraction": args.minimum_consensus_fraction,
        },
        "shared_covered_positions": result.shared_covered_positions,
        "callable_positions": result.callable_positions,
        "identical_consensus_positions": result.identical_consensus_positions,
        "consensus_difference_positions": len(result.differences),
    }
    with (args.output_dir / "summary.json").open("w") as handle:
        json.dump(summary, handle, indent=2, sort_keys=True)
        handle.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
