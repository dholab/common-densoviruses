#!/usr/bin/env python3
"""Render the two-sample EsViritu priority campaign."""

from __future__ import annotations

import argparse
from pathlib import Path

from densovirus_sra.esviritu_campaign import render_esviritu_campaign


EXPERIMENT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_STAGING = Path("/staging/groups/oconnor_group/32783/esviritu")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--staging-root", type=Path, default=DEFAULT_STAGING)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=EXPERIMENT_ROOT / "manifests" / "esviritu-priority.tsv",
    )
    parser.add_argument(
        "--run-dir",
        type=Path,
        default=EXPERIMENT_ROOT / "campaigns" / "esviritu-priority",
    )
    args = parser.parse_args()

    root = args.staging_root
    summary = render_esviritu_campaign(
        args.manifest,
        args.run_dir,
        root,
        root / "container" / "esviritu-1.3.4.sif",
        root / "db" / "v3.2.4",
        root / "filter",
    )
    print(f"total runs: {summary.total_runs}")
    print(f"queued: {summary.queued_runs}")
    print(f"submit: {summary.submit_path}")


if __name__ == "__main__":
    main()
