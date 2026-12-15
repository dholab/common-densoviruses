#!/usr/bin/env python3
"""Reconcile the production manifest with staging artifacts."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from densovirus_sra.campaign import sha256_file
from densovirus_sra.config import load_config
from densovirus_sra.reconcile import read_staging_artifacts, reconcile, write_reconciliation


EXPERIMENT_ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--allow-pending", action="store_true")
    parser.add_argument(
        "--config", type=Path, default=EXPERIMENT_ROOT / "config" / "workflow.toml"
    )
    args = parser.parse_args()

    config = load_config(args.config)
    manifest_path = EXPERIMENT_ROOT / "manifests" / "sra-runs.tsv"
    with manifest_path.open(encoding="utf-8", newline="") as handle:
        expected = list(csv.DictReader(handle, delimiter="\t"))
    runs = [row["run_accession"] for row in expected]
    reference_sha256 = sha256_file(EXPERIMENT_ROOT / "references" / "densovirus.fasta")
    artifacts = read_staging_artifacts(config.staging_root, runs)
    result = reconcile(
        expected,
        artifacts,
        reference_sha256,
        allow_pending=args.allow_pending,
    )
    output = EXPERIMENT_ROOT / "results" / "reconciliation.tsv"
    write_reconciliation(result, output)
    print(f"expected runs: {len(expected):,}")
    for category, accessions in result.by_category.items():
        print(f"{category}: {len(accessions):,}")
    print(f"output: {output}")


if __name__ == "__main__":
    main()
