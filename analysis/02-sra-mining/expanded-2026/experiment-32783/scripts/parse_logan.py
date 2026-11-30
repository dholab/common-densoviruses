#!/usr/bin/env python3
"""Parse Logan SAM evidence and write the canonical candidate-run tables."""

from __future__ import annotations

import argparse
from pathlib import Path

from densovirus_sra.config import load_config
from densovirus_sra.logan import write_evidence


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sam", type=Path, required=True)
    parser.add_argument(
        "--config", type=Path, default=PROJECT_ROOT / "config" / "workflow.toml"
    )
    parser.add_argument("--metadata-dir", type=Path, default=PROJECT_ROOT / "metadata")
    parser.add_argument(
        "--provenance",
        type=Path,
        default=PROJECT_ROOT / "provenance" / "logan-input.json",
    )
    args = parser.parse_args()
    config = load_config(args.config)
    expected_references = {
        f"densovirus.{accession if '.' in accession else accession + '.1'}"
        for accession in config.reference_accessions
    }
    summary = write_evidence(
        args.sam,
        args.metadata_dir,
        args.provenance,
        config.thresholds.min_mapq,
        config.thresholds.min_aligned_bases,
        config.thresholds.expected_runs,
        expected_references,
    )
    print(f"records: {summary['record_count']:,}")
    print(f"unique runs: {summary['unique_run_count']:,}")
    print(f"references: {summary['reference_count']}")
    print(f"selected runs: {summary['selected_run_count']:,}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
