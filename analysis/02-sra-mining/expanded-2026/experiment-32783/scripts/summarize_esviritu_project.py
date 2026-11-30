#!/usr/bin/env python3
"""Reconcile project-wide EsViritu/LGE entry archives into compact tables."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from densovirus_sra.esviritu_project_summary import summarize_project


EXPERIMENT_ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=EXPERIMENT_ROOT / "manifests" / "prjeb76548-runs.tsv",
    )
    parser.add_argument(
        "--results-root",
        type=Path,
        default=Path("/staging/groups/oconnor_group/32783/esviritu/project/results"),
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=EXPERIMENT_ROOT / "results" / "esviritu-project",
    )
    args = parser.parse_args()
    summary = summarize_project(args.manifest, args.results_root, args.output_dir)
    print(json.dumps(summary.__dict__, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
