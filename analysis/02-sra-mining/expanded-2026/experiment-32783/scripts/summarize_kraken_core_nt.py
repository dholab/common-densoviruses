#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

from densovirus_sra.kraken_core_nt_summary import summarize_directories


def parse_source(value: str) -> tuple[str, Path]:
    name, separator, path = value.partition("=")
    if not separator or not name or not path:
        raise argparse.ArgumentTypeError("source must be NAME=PATH")
    return name, Path(path)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", action="append", type=parse_source, required=True)
    parser.add_argument("--run-output", type=Path, required=True)
    parser.add_argument("--taxon-output", type=Path, required=True)
    parser.add_argument("--viral-output", type=Path, required=True)
    args = parser.parse_args()
    summarize_directories(
        args.source,
        run_output=args.run_output,
        taxon_output=args.taxon_output,
        viral_output=args.viral_output,
    )
    run_count = sum(1 for _ in args.run_output.open()) - 1
    print(f"summarized {run_count} runs")


if __name__ == "__main__":
    main()
