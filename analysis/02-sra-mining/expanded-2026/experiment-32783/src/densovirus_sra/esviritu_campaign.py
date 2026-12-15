"""Render the exact two-run EsViritu HTCondor campaign."""

from __future__ import annotations

import csv
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import re


EXPERIMENT_ROOT = Path(__file__).resolve().parents[2]
APPROVED_RUNS = ("ERR13760299", "ERR13760302")
QUEUE_FIELDS = (
    "run_accession",
    "layout",
    "cpus",
    "memory_mb",
    "disk_kib",
    "expected_bytes",
)
RUN_PATTERN = re.compile(r"^[DES]RR[0-9]+$")


@dataclass(frozen=True)
class CampaignSummary:
    total_runs: int
    queued_runs: int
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
    if len(rows) != len(APPROVED_RUNS):
        raise ValueError(f"manifest must contain exactly {len(APPROVED_RUNS)} runs")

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
        if run not in APPROVED_RUNS:
            raise ValueError(f"run is not approved for this campaign: {run}")
        seen.add(run)
        if row["layout"] != "SE":
            raise ValueError(f"EsViritu priority run must be single-end: {run}")
        for field in ("cpus", "memory_mb", "disk_kib", "expected_bytes"):
            if not row[field].isdigit() or int(row[field]) <= 0:
                raise ValueError(f"{field} must be a positive integer for {run}")

    if seen != set(APPROVED_RUNS):
        raise ValueError("manifest does not contain exactly the approved run set")
    return rows


def _staging_path(path: Path, staging_root: Path, label: str) -> str:
    path = Path(os.path.normpath(str(path)))
    staging_root = Path(os.path.normpath(str(staging_root)))
    if not path.is_absolute() or not staging_root.is_absolute():
        raise ValueError(f"{label} and staging root must be absolute paths")
    try:
        path.relative_to(staging_root)
    except ValueError as exc:
        raise ValueError(f"{label} must be within staging root") from exc
    return str(path)


def _sidecar_digest(path: Path) -> str:
    sidecar = Path(f"{path}.sha256")
    try:
        fields = sidecar.read_text(encoding="utf-8").split()
    except OSError:
        return "pending"
    return fields[0] if fields and re.fullmatch(r"[0-9a-f]{64}", fields[0]) else "pending"


def render_esviritu_campaign(
    manifest: Path,
    run_dir: Path,
    staging_root: Path,
    container_image: Path,
    database_dir: Path,
    filter_dir: Path,
) -> CampaignSummary:
    """Render a fixed-scope, staging-backed two-sample EsViritu campaign."""

    rows = _read_manifest(manifest)
    staging = str(Path(os.path.normpath(str(staging_root))))
    image = _staging_path(container_image, staging_root, "container image")
    database = _staging_path(database_dir, staging_root, "database directory")
    filter_path = _staging_path(filter_dir, staging_root, "filter directory")

    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "logs").mkdir(exist_ok=True)
    queue_path = run_dir / "queue.tsv"
    with queue_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        for row in rows:
            writer.writerow([row[field] for field in QUEUE_FIELDS])

    template = (EXPERIMENT_ROOT / "condor" / "esviritu.sub.template").read_text(
        encoding="utf-8"
    )
    substitutions = {
        "@@CONTAINER_IMAGE@@": f"file://{image}",
        "@@LOG_DIR@@": str((run_dir / "logs").resolve()),
        "@@QUEUE_PATH@@": str(queue_path.resolve()),
        "@@STAGING_ROOT@@": staging,
        "@@DATABASE_DIR@@": database,
        "@@FILTER_DIR@@": filter_path,
    }
    submit = template
    for marker, value in substitutions.items():
        submit = submit.replace(marker, value)
    if "@@" in submit:
        raise ValueError("unresolved EsViritu submit template marker")
    submit_path = run_dir / "map.sub"
    submit_path.write_text(submit, encoding="utf-8")

    metadata = {
        "container_image": image,
        "container_image_sha256": _sidecar_digest(container_image),
        "counts": {"queued": len(rows), "total": len(rows)},
        "database": database,
        "database_archive_sha256": _sidecar_digest(database_dir),
        "database_version": "v3.2.4",
        "esviritu_version": "1.3.4",
        "filter_dir": filter_path,
        "filter_sha256": _sidecar_digest(filter_dir / "filter_seqs.fna"),
        "manifest": str(manifest.resolve()),
        "manifest_sha256": sha256_file(manifest),
        "min_align_length": 70,
        "passes": ["sensitivity", "host_filtered"],
        "runs": [row["run_accession"] for row in rows],
        "staging_root": staging,
    }
    (run_dir / "run_metadata.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return CampaignSummary(
        total_runs=len(rows),
        queued_runs=len(rows),
        submit_path=submit_path,
        queue_path=queue_path,
    )
