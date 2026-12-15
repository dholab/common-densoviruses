#!/usr/bin/env python3
"""Validate one database-qualified Kraken2/Bracken evidence package."""

from __future__ import annotations

import argparse
from pathlib import Path

from densovirus_sra.kraken_core_nt_archive import validate_kraken_archive


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--checksum", required=True, type=Path)
    parser.add_argument("--status", required=True, type=Path)
    parser.add_argument("--expected-method-id")
    parser.add_argument("--expected-database-lock-sha256")
    parser.add_argument("--expected-container-sha256")
    args = parser.parse_args()
    result = validate_kraken_archive(
        args.archive,
        args.checksum,
        args.status,
        expected_method_id=args.expected_method_id,
        expected_database_lock_sha256=args.expected_database_lock_sha256,
        expected_container_sha256=args.expected_container_sha256,
    )
    print(
        f"{result.run_accession}\t{result.database_id}\t{result.outcome}\t{result.input_reads}\t"
        f"{result.classified_reads}\t{result.unclassified_reads}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
