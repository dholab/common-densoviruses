"""Render deterministic, resumable HTCondor campaigns."""

from __future__ import annotations

import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import re


EXPERIMENT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_STAGING_ROOT = Path("/staging/groups/oconnor_group/32783")
DEFAULT_CONTAINER_IMAGE = (
    DEFAULT_STAGING_ROOT / "container" / "densovirus-sra-32783.sif"
)
QUEUE_FIELDS = (
    "run_accession",
    "preset",
    "layout",
    "cpus",
    "memory_mb",
    "disk_kib",
    "expected_bytes",
    "preset_flag",
    "resource_flag",
)
RUN_PATTERN = re.compile(r"^[DES]RR[0-9]+$")


@dataclass(frozen=True)
class CampaignSummary:
    total_runs: int
    completed_runs: int
    queued_runs: int
    submit_path: Path
    queue_path: Path


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _checksum_record(path: Path) -> tuple[str, str] | None:
    try:
        fields = path.read_text(encoding="utf-8").strip().split()
    except OSError:
        return None
    if len(fields) != 2 or not re.fullmatch(r"[0-9a-f]{64}", fields[0]):
        return None
    return fields[0], fields[1].lstrip("*")


def _metrics_valid(path: Path, run: str) -> bool:
    integer_fields = (
        "distinct_mapped_templates",
        "alignment_records",
        "primary_alignments",
        "secondary_alignments",
        "supplementary_alignments",
        "multi_reference_templates",
    )
    try:
        with path.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
    except (OSError, csv.Error):
        return False
    return (
        len(rows) == 1
        and rows[0].get("run_accession") == run
        and all(rows[0].get(field, "").isdigit() for field in integer_fields)
    )


def validated_completed_runs(staging_root: Path, reference_sha256: str) -> set[str]:
    """Return runs whose status, checksum, BAM, index, and metrics all validate."""

    if not staging_root.is_dir():
        return set()
    completed: set[str] = set()
    for status_path in sorted(staging_root.glob("*.status.json")):
        run = status_path.name.removesuffix(".status.json")
        if not RUN_PATTERN.fullmatch(run):
            continue
        try:
            status = json.loads(status_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        bam = staging_root / f"{run}.mapped.bam"
        bai = staging_root / f"{run}.mapped.bam.bai"
        checksum = staging_root / f"{run}.mapped.bam.sha256"
        metrics = staging_root / f"{run}.metrics.tsv"
        record = _checksum_record(checksum)
        if (
            status.get("run_accession") != run
            or status.get("status") != "success"
            or status.get("reference_sha256") != reference_sha256
            or record is None
            or record[1] != bam.name
            or status.get("bam_sha256") != record[0]
            or not bam.is_file()
            or not bai.is_file()
            or bai.stat().st_size == 0
            or not _metrics_valid(metrics, run)
        ):
            continue
        if sha256_file(bam) == record[0]:
            completed.add(run)
    return completed


def _read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    seen: set[str] = set()
    for row in rows:
        missing = [field for field in QUEUE_FIELDS if field not in row]
        if missing:
            raise ValueError(f"manifest missing fields: {', '.join(missing)}")
        run = row["run_accession"]
        if not RUN_PATTERN.fullmatch(run):
            raise ValueError(f"invalid run accession in manifest: {run!r}")
        if run in seen:
            raise ValueError(f"duplicate run accession in manifest: {run}")
        seen.add(run)
    return rows


def _path_for_submit(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(EXPERIMENT_ROOT))
    except ValueError:
        return str(path.resolve())


def _read_image_checksum(image: Path) -> str:
    record = _checksum_record(Path(str(image) + ".sha256"))
    return record[0] if record else "pending"


def _container_image_for_submit(image: Path) -> str:
    image_text = str(image)
    if image.is_absolute() and image.parts[1:2] in (("staging",), ("projects",)):
        return f"file://{image_text}"
    return image_text


def render_campaign(
    manifest: Path,
    run_dir: Path,
    max_materialize: int,
    completed: set[str],
    *,
    staging_root: Path = DEFAULT_STAGING_ROOT,
    container_image: Path = DEFAULT_CONTAINER_IMAGE,
    reference: Path | None = None,
) -> CampaignSummary:
    """Render submit, queue, and provenance files for unfinished manifest rows."""

    if max_materialize <= 0:
        raise ValueError("max_materialize must be positive")
    rows = _read_manifest(manifest)
    manifest_runs = {row["run_accession"] for row in rows}
    completed_in_manifest = manifest_runs & completed
    queued = [row for row in rows if row["run_accession"] not in completed_in_manifest]

    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "logs").mkdir(exist_ok=True)
    queue_path = run_dir / "queue.tsv"
    with queue_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        for row in queued:
            writer.writerow([row[field] or "none" for field in QUEUE_FIELDS])

    template_path = EXPERIMENT_ROOT / "condor" / "map.sub.template"
    template = template_path.read_text(encoding="utf-8")
    substitutions = {
        "@@CONTAINER_IMAGE@@": _container_image_for_submit(container_image),
        "@@MAX_MATERIALIZE@@": str(max_materialize),
        "@@LOG_DIR@@": _path_for_submit(run_dir / "logs"),
        "@@STAGING_ROOT@@": str(staging_root),
        "@@QUEUE_PATH@@": _path_for_submit(queue_path),
    }
    submit = template
    for marker, value in substitutions.items():
        submit = submit.replace(marker, value)
    if "@@" in submit:
        raise ValueError("unresolved submit template marker")
    submit_path = run_dir / "map.sub"
    submit_path.write_text(submit, encoding="utf-8")

    reference = reference or EXPERIMENT_ROOT / "references" / "densovirus.fasta"
    metadata = {
        "container_image": str(container_image),
        "container_image_sha256": _read_image_checksum(container_image),
        "counts": {
            "completed": len(completed_in_manifest),
            "queued": len(queued),
            "total": len(rows),
        },
        "manifest": _path_for_submit(manifest),
        "manifest_sha256": sha256_file(manifest),
        "max_materialize": max_materialize,
        "queue_fields": list(QUEUE_FIELDS),
        "reference": _path_for_submit(reference),
        "reference_sha256": sha256_file(reference),
        "staging_root": str(staging_root),
    }
    (run_dir / "run_metadata.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return CampaignSummary(
        total_runs=len(rows),
        completed_runs=len(completed_in_manifest),
        queued_runs=len(queued),
        submit_path=submit_path,
        queue_path=queue_path,
    )
