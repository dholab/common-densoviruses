#!/usr/bin/env python3
"""Build production and representative-smoke CHTC run manifests."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from densovirus_sra.config import load_config
from densovirus_sra.manifest import build_manifest, select_smoke_runs, write_manifest
from densovirus_sra.metadata import read_run_metadata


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
        "--metadata",
        type=Path,
        default=PROJECT_ROOT / "metadata" / "ncbi-runinfo.tsv",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=PROJECT_ROOT / "manifests" / "sra-runs.tsv",
    )
    parser.add_argument(
        "--smoke-output",
        type=Path,
        default=PROJECT_ROOT / "manifests" / "smoke-runs.tsv",
    )
    args = parser.parse_args()
    config = load_config(args.config)
    with args.logan_runs.open(newline="") as handle:
        logan_rows = list(csv.DictReader(handle, delimiter="\t"))
    rows = build_manifest(logan_rows, read_run_metadata(args.metadata), config.resources)
    if len(rows) != config.thresholds.expected_runs:
        raise SystemExit(
            f"manifest has {len(rows)} rows; expected {config.thresholds.expected_runs}"
        )
    if len({row.run_accession for row in rows}) != len(rows):
        raise SystemExit("manifest contains duplicate run accessions")
    write_manifest(rows, args.output)
    smoke = select_smoke_runs(rows)
    write_manifest(smoke, args.smoke_output)
    print(f"production runs: {len(rows):,}")
    print(f"smoke runs: {len(smoke):,}")
    print(f"size fallbacks: {sum(bool(row.resource_flag) for row in rows):,}")
    print(f"preset fallbacks: {sum(bool(row.preset_flag) for row in rows):,}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
