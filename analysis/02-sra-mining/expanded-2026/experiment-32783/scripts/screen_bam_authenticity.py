#!/usr/bin/env python3
"""Stream a BAM through the ERR13760299 authenticity summaries."""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

from densovirus_sra.authenticity import analyze_sam, read_fasta, write_outputs


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bam", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--minimum-mapq", type=int, default=20)
    parser.add_argument("--terminal-positions", type=int, default=10)
    args = parser.parse_args()

    references = read_fasta(args.reference)
    command = ["samtools", "view", "-h", str(args.bam)]
    process = subprocess.Popen(command, stdout=subprocess.PIPE, text=True)
    assert process.stdout is not None
    try:
        result = analyze_sam(
            process.stdout,
            references,
            min_mapq=args.minimum_mapq,
            terminal_positions=args.terminal_positions,
        )
    finally:
        process.stdout.close()
    return_code = process.wait()
    if return_code:
        raise subprocess.CalledProcessError(return_code, command)
    write_outputs(result, args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
