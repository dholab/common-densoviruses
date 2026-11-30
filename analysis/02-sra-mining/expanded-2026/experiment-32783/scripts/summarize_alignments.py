#!/usr/bin/env python3
"""Write mapped-alignment metrics from SAM text on standard input."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from densovirus_sra.bam_metrics import summarize_sam


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", required=True)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    metrics = summarize_sam(sys.stdin)
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerows(metrics.to_tsv_rows(args.run))


if __name__ == "__main__":
    main()
