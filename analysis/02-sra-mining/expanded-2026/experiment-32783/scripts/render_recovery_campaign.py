#!/usr/bin/env python3
"""Render a recovery-only HTCondor campaign from a production cluster."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import subprocess

from densovirus_sra.campaign import (
    DEFAULT_CONTAINER_IMAGE,
    QUEUE_FIELDS,
    sha256_file,
    validated_completed_runs,
)
from densovirus_sra.config import load_config
from densovirus_sra.recovery import select_recovery_rows


EXPERIMENT_ROOT = Path(__file__).resolve().parents[1]


def condor_rows(command: list[str]) -> list[tuple[int, int]]:
    result = subprocess.run(command, check=True, capture_output=True, text=True)
    rows: list[tuple[int, int]] = []
    for line in result.stdout.splitlines():
        if line.strip():
            first, second = line.split()[:2]
            rows.append((int(first), int(second)))
    return rows


def read_queue(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return [
            dict(zip(QUEUE_FIELDS, fields, strict=True))
            for fields in csv.reader(handle, delimiter="\t")
        ]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cluster", type=int, required=True)
    parser.add_argument("--max-materialize", type=int, default=25)
    parser.add_argument(
        "--config", type=Path, default=EXPERIMENT_ROOT / "config" / "workflow.toml"
    )
    args = parser.parse_args()

    config = load_config(args.config)
    production_dir = EXPERIMENT_ROOT / "campaigns" / "production"
    recovery_dir = EXPERIMENT_ROOT / "campaigns" / "recovery"
    production_queue = read_queue(production_dir / "queue.tsv")
    run_by_process = {
        process: row["run_accession"] for process, row in enumerate(production_queue)
    }

    history = condor_rows(
        [
            "condor_history",
            str(args.cluster),
            "-limit",
            "5000",
            "-constraint",
            "JobStatus == 4 && ExitCode != 0",
            "-af",
            "ProcId",
            "ExitCode",
        ]
    )
    live = condor_rows(
        ["condor_q", str(args.cluster), "-af", "ProcId", "JobStatus"]
    )
    failed_processes = {process for process, _ in history}
    held_processes = {process for process, status in live if status == 5}
    active_processes = {process for process, status in live if status in {1, 2, 6, 7}}
    referenced_processes = failed_processes | held_processes | active_processes
    missing_processes = sorted(referenced_processes - run_by_process.keys())
    if missing_processes:
        raise ValueError(f"process IDs absent from production queue: {missing_processes}")

    candidate_runs = {run_by_process[p] for p in failed_processes | held_processes}
    active_runs = {run_by_process[p] for p in active_processes}
    reference = EXPERIMENT_ROOT / "references" / "densovirus.fasta"
    reference_sha256 = sha256_file(reference)
    completed_runs = validated_completed_runs(config.staging_root, reference_sha256)

    manifest_path = EXPERIMENT_ROOT / "manifests" / "sra-runs.tsv"
    with manifest_path.open(encoding="utf-8", newline="") as handle:
        manifest = {row["run_accession"]: row for row in csv.DictReader(handle, delimiter="\t")}
    bases_by_run = {
        run: int(row["bases"] or 0) for run, row in manifest.items()
    }
    selected = select_recovery_rows(
        production_queue,
        bases_by_run=bases_by_run,
        candidate_runs=candidate_runs,
        completed_runs=completed_runs,
        active_runs=active_runs,
    )

    recovery_dir.mkdir(parents=True, exist_ok=True)
    (recovery_dir / "logs").mkdir(exist_ok=True)
    queue_path = recovery_dir / "queue.tsv"
    with queue_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        for row in selected:
            writer.writerow([row[field] or "none" for field in QUEUE_FIELDS])

    template = (EXPERIMENT_ROOT / "condor" / "map.sub.template").read_text()
    replacements = {
        "@@CONTAINER_IMAGE@@": f"file://{DEFAULT_CONTAINER_IMAGE}",
        "@@MAX_MATERIALIZE@@": str(args.max_materialize),
        "@@LOG_DIR@@": "campaigns/recovery/logs",
        "@@STAGING_ROOT@@": str(config.staging_root),
        "@@QUEUE_PATH@@": "campaigns/recovery/queue.tsv",
    }
    submit = template
    for marker, value in replacements.items():
        submit = submit.replace(marker, value)
    if "@@" in submit:
        raise ValueError("unresolved submit template marker")
    (recovery_dir / "map.sub").write_text(submit, encoding="utf-8")

    metadata = {
        "source_cluster": args.cluster,
        "counts": {
            "terminal_failed": len(failed_processes),
            "held": len(held_processes),
            "active_excluded": len(active_processes),
            "completed_excluded": len(candidate_runs & completed_runs),
            "queued": len(selected),
        },
        "disk_formula": "max(original_request, 6 * bases + 20 GiB), capped at 2048 GiB",
        "max_materialize": args.max_materialize,
        "production_queue_sha256": sha256_file(production_dir / "queue.tsv"),
        "manifest_sha256": sha256_file(manifest_path),
        "reference_sha256": reference_sha256,
        "staging_root": str(config.staging_root),
        "candidate_runs": sorted(candidate_runs),
        "active_runs_excluded": sorted(active_runs),
        "queued_runs": [row["run_accession"] for row in selected],
    }
    (recovery_dir / "run_metadata.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"source cluster: {args.cluster}")
    print(f"terminal failures: {len(failed_processes)}")
    print(f"held: {len(held_processes)}")
    print(f"active excluded: {len(active_processes)}")
    print(f"validated candidates excluded: {len(candidate_runs & completed_runs)}")
    print(f"recovery queued: {len(selected)}")
    print(f"submit: {recovery_dir / 'map.sub'}")


if __name__ == "__main__":
    main()
