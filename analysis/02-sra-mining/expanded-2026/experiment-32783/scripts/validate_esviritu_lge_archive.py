#!/usr/bin/env python3
"""Validate one EsViritu entry archive before reuse or LGE transfer."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from densovirus_sra.esviritu_lge_archive import validate_lge_archive


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--checksum", required=True, type=Path)
    parser.add_argument("--status", required=True, type=Path)
    parser.add_argument("--skip-bam-check", action="store_true")
    args = parser.parse_args()
    result = validate_lge_archive(
        args.archive,
        args.checksum,
        args.status,
        verify_bam=not args.skip_bam_check,
    )
    print(json.dumps(result.__dict__, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
