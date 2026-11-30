#!/usr/bin/env python3
"""Fetch and pin the five exact-version densovirus reference sequences."""

from __future__ import annotations

import argparse
from pathlib import Path

from densovirus_sra.config import load_config
from densovirus_sra.references import fetch_references, write_reference_bundle


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config", type=Path, default=PROJECT_ROOT / "config" / "workflow.toml"
    )
    parser.add_argument(
        "--cache",
        type=Path,
        default=PROJECT_ROOT / "cache" / "ncbi" / "nuccore-records.fasta",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=PROJECT_ROOT / "references" / "densovirus.fasta",
    )
    parser.add_argument(
        "--provenance",
        type=Path,
        default=PROJECT_ROOT / "provenance" / "references.tsv",
    )
    parser.add_argument("--refresh", action="store_true")
    args = parser.parse_args()

    config = load_config(args.config)
    records = fetch_references(
        config.reference_accessions, args.cache, refresh=args.refresh
    )
    write_reference_bundle(records, args.output, args.provenance)
    for record in records:
        print(
            f"{record.requested_accession}\t{record.accession_version}\t"
            f"{len(record.sequence)}\t{record.sha256}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
