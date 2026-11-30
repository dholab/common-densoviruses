#!/usr/bin/env python3
"""Fetch and normalize NCBI metadata for all Logan-selected runs."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from densovirus_sra.config import load_config
from densovirus_sra.metadata import (
    enrich_with_biosamples,
    fetch_biosamples,
    fetch_runinfo,
    write_biosample_metadata,
    write_run_metadata,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config", type=Path, default=PROJECT_ROOT / "config" / "workflow.toml"
    )
    parser.add_argument(
        "--logan-runs",
        type=Path,
        default=PROJECT_ROOT / "metadata" / "logan-runs.tsv",
    )
    parser.add_argument(
        "--cache-dir", type=Path, default=PROJECT_ROOT / "cache" / "ncbi"
    )
    parser.add_argument(
        "--run-output",
        type=Path,
        default=PROJECT_ROOT / "metadata" / "ncbi-runinfo.tsv",
    )
    parser.add_argument(
        "--biosample-output",
        type=Path,
        default=PROJECT_ROOT / "metadata" / "ncbi-biosample.tsv",
    )
    args = parser.parse_args()
    config = load_config(args.config)
    with args.logan_runs.open(newline="") as handle:
        accessions = [
            row["run_accession"]
            for row in csv.DictReader(handle, delimiter="\t")
        ]
    if len(accessions) != config.thresholds.expected_runs:
        raise SystemExit(
            f"Logan table has {len(accessions)} rows; "
            f"expected {config.thresholds.expected_runs}"
        )
    runs = fetch_runinfo(accessions, args.cache_dir)
    biosamples = fetch_biosamples(
        [row.biosample for row in runs if row.biosample], args.cache_dir
    )
    enriched = enrich_with_biosamples(runs, biosamples)
    write_run_metadata(enriched, args.run_output)
    write_biosample_metadata(biosamples, args.biosample_output)
    missing = sum(row.metadata_status != "ok" for row in enriched)
    print(f"runs: {len(enriched):,}")
    print(f"biosamples: {len(biosamples):,}")
    print(f"missing RunInfo: {missing:,}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
