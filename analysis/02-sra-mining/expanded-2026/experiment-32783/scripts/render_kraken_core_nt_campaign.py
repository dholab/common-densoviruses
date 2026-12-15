#!/usr/bin/env python3
"""Render experiment 32783 core-nt production shards."""

from __future__ import annotations

import argparse
from pathlib import Path

from densovirus_sra.kraken_core_nt_campaign import render_campaign


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=Path("manifests/prjeb76548-runs.tsv"))
    parser.add_argument("--output", type=Path, default=Path("campaigns/kraken-core-nt-production"))
    args = parser.parse_args()
    summary = render_campaign(args.manifest, args.output)
    print(f"rendered {summary['run_count']} runs in {summary['shard_count']} shards")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
