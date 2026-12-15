#!/usr/bin/env python3
"""Render the compact strong-densovirus reconciliation report."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from densovirus_sra.strong_signal_reconcile import Reconciliation, render_report


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--expected-run-count", type=int)
    return parser.parse_args()


def read_table(path: Path) -> list[dict[str, object]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    args = arguments()
    result = Reconciliation(
        read_table(args.results_dir / "run-summary.tsv"),
        read_table(args.results_dir / "biosample-summary.tsv"),
        read_table(args.results_dir / "project-summary.tsv"),
        read_table(args.results_dir / "candidate-interpretation.tsv"),
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(render_report(result, expected_run_count=args.expected_run_count), encoding="utf-8")


if __name__ == "__main__":
    main()
