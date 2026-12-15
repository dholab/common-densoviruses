#!/usr/bin/env python3
"""Build compact cross-pass EsViritu result tables."""

from __future__ import annotations

import argparse
from pathlib import Path

from densovirus_sra.esviritu_summary import summarize_esviritu_results


EXPERIMENT_ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--raw-root",
        type=Path,
        default=EXPERIMENT_ROOT / "results" / "esviritu" / "raw",
    )
    parser.add_argument(
        "--summary",
        type=Path,
        default=EXPERIMENT_ROOT / "results" / "esviritu" / "four-pass-summary.tsv",
    )
    parser.add_argument(
        "--comparison",
        type=Path,
        default=EXPERIMENT_ROOT / "results" / "esviritu" / "candidate-validation.tsv",
    )
    args = parser.parse_args()

    result = summarize_esviritu_results(args.raw_root, args.summary, args.comparison)
    print(f"pass tables: {result.pass_tables}")
    print(f"summary rows: {result.summary_rows}")
    print(f"candidate rows: {result.candidate_rows}")


if __name__ == "__main__":
    main()
