#!/usr/bin/env python3
"""Render smoke or production HTCondor submission files."""

from __future__ import annotations

import argparse
from pathlib import Path

from densovirus_sra.campaign import render_campaign, sha256_file, validated_completed_runs
from densovirus_sra.config import load_config


EXPERIMENT_ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--campaign", choices=("smoke", "production"), required=True)
    parser.add_argument(
        "--config", type=Path, default=EXPERIMENT_ROOT / "config" / "workflow.toml"
    )
    parser.add_argument("--max-materialize", type=int)
    parser.add_argument("--container-image", type=Path)
    args = parser.parse_args()

    config = load_config(args.config)
    reference = EXPERIMENT_ROOT / "references" / "densovirus.fasta"
    reference_sha256 = sha256_file(reference)
    completed = validated_completed_runs(config.staging_root, reference_sha256)
    manifest_name = "smoke-runs.tsv" if args.campaign == "smoke" else "sra-runs.tsv"
    image = args.container_image or (
        config.staging_root / "container" / "densovirus-sra-32783.sif"
    )
    summary = render_campaign(
        EXPERIMENT_ROOT / "manifests" / manifest_name,
        EXPERIMENT_ROOT / "campaigns" / args.campaign,
        args.max_materialize or config.max_materialize,
        completed,
        staging_root=config.staging_root,
        container_image=image,
        reference=reference,
    )
    print(f"campaign: {args.campaign}")
    print(f"total runs: {summary.total_runs:,}")
    print(f"validated complete: {summary.completed_runs:,}")
    print(f"queued: {summary.queued_runs:,}")
    print(f"submit: {summary.submit_path}")


if __name__ == "__main__":
    main()
