"""Render the isolated PRJEB76548 dual-pass EsViritu HTCondor campaign."""

from __future__ import annotations

import csv
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import re
from typing import Sequence

from .esviritu_lge_archive import ArchiveValidationError, validate_lge_archive


EXPERIMENT_ROOT = Path(__file__).resolve().parents[2]
EXPECTED_PROJECT = "PRJEB76548"
EXPECTED_RUNS = 768
PASSES = ("sensitivity", "host_filtered")
IMAGE_SHA256 = "3eee6f74f7687e5697f1391251b7b393ac93c34e6187e7a03b54b2ee0c4b76bd"
PANGENOME_SHA256 = "72b90cb934bd43138e7bc4f9a1220ef7116d5ea9c0d40af8d5892e5f66de298b"
FILTER_SHA256 = "5ea66a77fa9d829b255ac3ed5e182837fe8c856519f02d243411b627630996e8"
RUN_PATTERN = re.compile(r"^ERR[0-9]+$")
QUEUE_FIELDS = (
    "run_accession",
    "layout",
    "original_spots",
    "original_reads",
    "base_count",
    "cpus",
    "memory_mb",
    "disk_kib",
    "reported_fastq_bytes",
    "fastq_ftp",
)


@dataclass(frozen=True)
class ProjectCampaignSummary:
    total_runs: int
    queued_runs: int
    skipped_complete: int
    submit_path: Path
    queue_path: Path


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != EXPECTED_RUNS:
        raise ValueError(f"project manifest must contain exactly {EXPECTED_RUNS} runs")
    seen: set[str] = set()
    for row in rows:
        missing = [field for field in QUEUE_FIELDS if field not in row]
        if missing:
            raise ValueError(f"manifest missing fields: {', '.join(missing)}")
        run = row["run_accession"]
        if not RUN_PATTERN.fullmatch(run):
            raise ValueError(f"invalid run accession: {run!r}")
        if run in seen:
            raise ValueError(f"duplicate run accession: {run}")
        seen.add(run)
        if row.get("study_accession") != EXPECTED_PROJECT:
            raise ValueError(f"run {run} is outside {EXPECTED_PROJECT}")
        if row["layout"] not in {"SE", "PE"}:
            raise ValueError(f"unsupported normalized layout for {run}: {row['layout']}")
        for field in (
            "original_spots",
            "original_reads",
            "base_count",
            "cpus",
            "memory_mb",
            "disk_kib",
            "reported_fastq_bytes",
        ):
            if not row[field].isdigit() or int(row[field]) <= 0:
                raise ValueError(f"{field} must be a positive integer for {run}")
        if int(row["cpus"]) != 4:
            raise ValueError(f"project EsViritu jobs require four CPUs: {run}")
    return sorted(rows, key=lambda row: row["run_accession"])


def select_project_smoke_runs(manifest: Path) -> list[dict[str, str]]:
    """Select a small deterministic smoke set from the frozen project manifest."""
    rows = _read_manifest(manifest)
    selected: dict[str, dict[str, str]] = {}
    for accession in ("ERR13760299", "ERR13760302"):
        selected[accession] = next(row for row in rows if row["run_accession"] == accession)
    for field in ("reported_fastq_bytes", "base_count"):
        row = max(rows, key=lambda item: (int(item[field]), item["run_accession"]))
        selected[row["run_accession"]] = row
    smallest = min(
        rows, key=lambda item: (int(item["reported_fastq_bytes"]), item["run_accession"])
    )
    selected[smallest["run_accession"]] = smallest
    return [selected[accession] for accession in sorted(selected)]


def _within(path: Path, root: Path, label: str) -> str:
    normalized = Path(os.path.normpath(str(path)))
    normalized_root = Path(os.path.normpath(str(root)))
    if not normalized.is_absolute() or not normalized_root.is_absolute():
        raise ValueError(f"{label} and staging root must be absolute")
    try:
        normalized.relative_to(normalized_root)
    except ValueError as exc:
        raise ValueError(f"{label} must be within staging root") from exc
    return str(normalized)


def _sidecar_digest(
    path: Path, sidecar: Path, expected: str, *, verify_contents: bool
) -> None:
    if not path.is_file():
        raise ValueError(f"missing staged asset: {path}")
    try:
        lines = sidecar.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise ValueError(f"missing asset checksum sidecar: {sidecar}") from exc
    observed: dict[str, str] = {}
    for line in lines:
        fields = line.split()
        if len(fields) >= 2 and re.fullmatch(r"[0-9a-f]{64}", fields[0]):
            observed[Path(fields[-1]).name] = fields[0]
    if observed.get(path.name) != expected:
        raise ValueError(f"checksum sidecar does not pin expected digest for {path}")
    if verify_contents and sha256_file(path) != expected:
        raise ValueError(f"staged asset content does not match expected digest: {path}")


def _read_json(path: Path) -> dict[str, object] | None:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    return value if isinstance(value, dict) else None


def completion_is_valid(run: str, results_root: Path) -> bool:
    """Require the run marker and both independently checksummed pass entries."""
    run_status = _read_json(results_root / f"{run}.esviritu-project.status.json")
    if not run_status or run_status.get("run_accession") != run:
        return False
    if run_status.get("state") != "complete" or not isinstance(
        run_status.get("entries"), dict
    ):
        return False
    entries = run_status["entries"]
    for pass_name in PASSES:
        archive = results_root / f"{run}.{pass_name}.esviritu-lge.tar.gz"
        checksum = Path(f"{archive}.sha256")
        status_path = results_root / f"{run}.{pass_name}.status.json"
        entry = entries.get(pass_name) if isinstance(entries, dict) else None
        if not isinstance(entry, dict):
            return False
        try:
            validation = validate_lge_archive(
                archive, checksum, status_path, verify_bam=True
            )
        except (ArchiveValidationError, OSError):
            return False
        if (
            validation.run_accession != run
            or validation.pass_name != pass_name
            or entry.get("archive") != archive.name
            or entry.get("archive_sha256") != validation.archive_sha256
            or entry.get("state", validation.state) != validation.state
        ):
            return False
    return True


def render_project_campaign(
    manifest: Path,
    run_dir: Path,
    staging_root: Path,
    container_image: Path,
    database_dir: Path,
    filter_dir: Path,
    *,
    results_root: Path,
    smoke: bool = False,
    verify_asset_contents: bool = False,
) -> ProjectCampaignSummary:
    """Render staging-only smoke or production jobs without widening priority scope."""
    all_rows = _read_manifest(manifest)
    rows = select_project_smoke_runs(manifest) if smoke else all_rows
    image = _within(container_image, staging_root, "container image")
    database = _within(database_dir, staging_root, "database directory")
    filter_path = _within(filter_dir, staging_root, "filter directory")
    results = _within(results_root, staging_root, "results directory")
    _sidecar_digest(
        container_image,
        Path(f"{container_image}.sha256"),
        IMAGE_SHA256,
        verify_contents=verify_asset_contents,
    )
    _sidecar_digest(
        database_dir / "virus_pathogen_database.fna",
        database_dir / "asset.sha256",
        PANGENOME_SHA256,
        verify_contents=verify_asset_contents,
    )
    _sidecar_digest(
        filter_dir / "filter_seqs.fna",
        Path(f"{filter_dir / 'filter_seqs.fna'}.sha256"),
        FILTER_SHA256,
        verify_contents=verify_asset_contents,
    )

    queued = [row for row in rows if not completion_is_valid(row["run_accession"], results_root)]
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "logs").mkdir(exist_ok=True)
    queue_path = run_dir / "queue.tsv"
    with queue_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerows([row[field] for field in QUEUE_FIELDS] for row in queued)

    template = (EXPERIMENT_ROOT / "condor" / "esviritu-project.sub.template").read_text(
        encoding="utf-8"
    )
    substitutions = {
        "@@CONTAINER_IMAGE@@": f"file://{image}",
        "@@DATABASE_DIR@@": database,
        "@@FILTER_DIR@@": filter_path,
        "@@IMAGE_SHA256@@": IMAGE_SHA256,
        "@@PANGENOME_SHA256@@": PANGENOME_SHA256,
        "@@FILTER_SHA256@@": FILTER_SHA256,
        "@@LOG_DIR@@": str((run_dir / "logs").resolve()),
        "@@QUEUE_PATH@@": str(queue_path.resolve()),
        "@@RESULTS_ROOT@@": results,
        "@@STAGING_ROOT@@": str(Path(os.path.normpath(str(staging_root)))),
    }
    submit = template
    for marker, value in substitutions.items():
        submit = submit.replace(marker, value)
    if "@@" in submit:
        raise ValueError("unresolved project EsViritu submit template marker")
    submit_path = run_dir / "map.sub"
    submit_path.write_text(submit, encoding="utf-8")

    metadata = {
        "assets": {
            "container_image": image,
            "database_dir": database,
            "filter_dir": filter_path,
            "image_sha256": IMAGE_SHA256,
            "pangenome_sha256": PANGENOME_SHA256,
            "filter_sha256": FILTER_SHA256,
        },
        "aggregate_requested": {
            "cpus": sum(int(row["cpus"]) for row in queued),
            "memory_mb": sum(int(row["memory_mb"]) for row in queued),
            "disk_kib": sum(int(row["disk_kib"]) for row in queued),
            "reported_fastq_bytes": sum(
                int(row["reported_fastq_bytes"]) for row in queued
            ),
        },
        "counts": {
            "total": len(rows),
            "queued": len(queued),
            "skipped_complete": len(rows) - len(queued),
        },
        "database_version": "v3.2.4",
        "damage": {"baseq": 20, "mapq": 20, "terminal_positions": 10},
        "esviritu_version": "1.3.4",
        "manifest": str(manifest.resolve()),
        "manifest_sha256": sha256_file(manifest),
        "max_materialize": 25,
        "asset_contents_verified": verify_asset_contents,
        "mode": "smoke" if smoke else "production",
        "passes": list(PASSES),
        "results_root": results,
        "runs_queued": [row["run_accession"] for row in queued],
    }
    (run_dir / "run_metadata.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return ProjectCampaignSummary(
        total_runs=len(rows),
        queued_runs=len(queued),
        skipped_complete=len(rows) - len(queued),
        submit_path=submit_path,
        queue_path=queue_path,
    )
