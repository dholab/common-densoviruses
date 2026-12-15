#!/usr/bin/env python3
"""Build canonical TSV and Markdown summaries for experiment 32783."""

from __future__ import annotations

import csv
from pathlib import Path

from densovirus_sra.reconcile import read_reconciliation
from densovirus_sra.report import build_report, write_report_markdown, write_report_tsv


EXPERIMENT_ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    manifest_path = EXPERIMENT_ROOT / "manifests" / "sra-runs.tsv"
    with manifest_path.open(encoding="utf-8", newline="") as handle:
        manifest = list(csv.DictReader(handle, delimiter="\t"))
    reconciliation = read_reconciliation(
        EXPERIMENT_ROOT / "results" / "reconciliation.tsv"
    )
    rows = build_report(manifest, reconciliation)
    results = EXPERIMENT_ROOT / "results"
    tsv = results / "sra-densovirus-metadata.tsv"
    markdown = results / "sra-densovirus-metadata.md"
    write_report_tsv(rows, tsv)
    write_report_markdown(rows, markdown, tsv.name)
    print(f"report rows: {len(rows):,}")
    print(f"TSV: {tsv}")
    print(f"Markdown: {markdown}")


if __name__ == "__main__":
    main()
