#!/usr/bin/env python3
"""Render the PRJEB76548 project-wide EsViritu campaign."""

from __future__ import annotations

import argparse
from pathlib import Path

from densovirus_sra.esviritu_project_campaign import render_project_campaign


EXPERIMENT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_STAGING = Path("/staging/groups/oconnor_group/32783/esviritu")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--staging-root", type=Path, default=DEFAULT_STAGING)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=EXPERIMENT_ROOT / "manifests" / "prjeb76548-runs.tsv",
    )
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--run-dir", type=Path)
    args = parser.parse_args()

    root = args.staging_root
    run_dir = args.run_dir or EXPERIMENT_ROOT / "campaigns" / (
        "esviritu-project-smoke" if args.smoke else "esviritu-project"
    )
    summary = render_project_campaign(
        args.manifest,
        run_dir,
        root,
        root / "container" / "esviritu-1.3.4.sif",
        root / "db" / "v3.2.4",
        root / "filter",
        results_root=root / "project" / "results",
        smoke=args.smoke,
        verify_asset_contents=True,
    )
    print(f"total runs: {summary.total_runs}")
    print(f"queued: {summary.queued_runs}")
    print(f"skipped complete: {summary.skipped_complete}")
    print(f"submit: {summary.submit_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
