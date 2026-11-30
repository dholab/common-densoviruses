"""Deterministic production sharding for the PRJEB76548 core-nt screen."""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

from .kraken_core_nt_method import production_method, production_method_id


FROZEN_MANIFEST_SHA256 = "96f8efa3835d206e52fb2b547b3eedc6132beb5eebab4af78b2e3b5eb38b1dbd"
REQUIRED_COLUMNS = {
    "run_accession",
    "study_accession",
    "sample_accession",
    "layout",
    "original_reads",
    "base_count",
    "reported_fastq_bytes",
    "disk_kib",
}


class CampaignError(ValueError):
    """Raised when a campaign input cannot produce the frozen scope."""


@dataclass(frozen=True)
class Run:
    run_accession: str
    sample_accession: str
    original_reads: int
    base_count: int
    reported_fastq_bytes: int
    disk_kib: int


@dataclass
class Shard:
    shard_id: str
    runs: list[Run] = field(default_factory=list)
    total_bases: int = 0

    def add(self, run: Run) -> None:
        self.runs.append(run)
        self.total_bases += run.base_count


def _sha256(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def _load_runs(path: Path, expected_sha256: str) -> list[Run]:
    if _sha256(path) != expected_sha256:
        raise CampaignError("source manifest checksum disagreement")
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or not REQUIRED_COLUMNS.issubset(reader.fieldnames):
            raise CampaignError("source manifest columns are incomplete")
        raw = list(reader)
    if len(raw) != 768:
        raise CampaignError("source manifest must contain exactly 768 runs")
    seen: set[str] = set()
    runs: list[Run] = []
    for row in raw:
        accession = row["run_accession"]
        if accession in seen:
            raise CampaignError(f"duplicate run accession: {accession}")
        seen.add(accession)
        if row["study_accession"] != "PRJEB76548" or row["layout"] != "SE":
            raise CampaignError(f"unexpected study or layout: {accession}")
        try:
            values = [int(row[name]) for name in ("original_reads", "base_count", "reported_fastq_bytes", "disk_kib")]
        except ValueError as exc:
            raise CampaignError(f"invalid numeric field: {accession}") from exc
        if any(value <= 0 for value in values):
            raise CampaignError(f"nonpositive numeric field: {accession}")
        runs.append(Run(accession, row["sample_accession"], *values))
    return runs


def _write_tsv(path: Path, fieldnames: list[str], records: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def render_campaign(
    manifest_path: Path,
    output_dir: Path,
    shard_count: int = 32,
    *,
    expected_manifest_sha256: str = FROZEN_MANIFEST_SHA256,
) -> dict[str, object]:
    """Render immutable least-loaded shard assignments and campaign metadata."""
    if shard_count != 32:
        raise CampaignError("production requires exactly 32 shards")
    runs = sorted(
        _load_runs(manifest_path, expected_manifest_sha256),
        key=lambda run: (-run.base_count, run.run_accession),
    )
    shards = [Shard(f"core-nt-{index:03d}") for index in range(1, shard_count + 1)]
    for run in runs:
        min(shards, key=lambda shard: (shard.total_bases, shard.shard_id)).add(run)

    output_dir.mkdir(parents=True, exist_ok=True)
    shard_dir = output_dir / "shards"
    shard_dir.mkdir(exist_ok=True)
    assignment_records: list[dict[str, object]] = []
    queue_records: list[dict[str, object]] = []
    shard_fields = ["ordinal", "run_accession", "original_reads", "base_count", "reported_fastq_bytes"]
    for shard in shards:
        records = []
        for ordinal, run in enumerate(shard.runs, 1):
            record = {
                "ordinal": ordinal,
                "run_accession": run.run_accession,
                "original_reads": run.original_reads,
                "base_count": run.base_count,
                "reported_fastq_bytes": run.reported_fastq_bytes,
            }
            records.append(record)
            assignment_records.append({"shard_id": shard.shard_id, **record, "sample_accession": run.sample_accession, "disk_kib": run.disk_kib})
        relative = Path("shards") / f"{shard.shard_id}.tsv"
        shard_path = output_dir / relative
        _write_tsv(shard_path, shard_fields, records)
        repository_root = Path(__file__).resolve().parents[2]
        try:
            queue_manifest = shard_path.resolve().relative_to(repository_root.resolve())
        except ValueError:
            queue_manifest = relative
        queue_records.append(
            {
                "shard_id": shard.shard_id,
                "shard_manifest": str(queue_manifest),
                "shard_manifest_sha256": _sha256(shard_path),
                "run_count": len(shard.runs),
                "total_bases": shard.total_bases,
                "total_reported_fastq_bytes": sum(run.reported_fastq_bytes for run in shard.runs),
                "maximum_base_count": max(run.base_count for run in shard.runs),
                "maximum_reported_fastq_bytes": max(run.reported_fastq_bytes for run in shard.runs),
                "maximum_disk_kib": max(run.disk_kib for run in shard.runs),
            }
        )
    _write_tsv(output_dir / "assignments.tsv", list(assignment_records[0]), assignment_records)
    _write_tsv(output_dir / "queue.tsv", list(queue_records[0]), queue_records)
    with (output_dir / "queue.condor").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        for record in queue_records:
            writer.writerow(record.values())
    with (output_dir / "pilot-001.condor").open("w", newline="", encoding="utf-8") as handle:
        csv.writer(handle, delimiter="\t", lineterminator="\n").writerow(queue_records[0].values())
    with (output_dir / "remaining-31.condor").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        for record in queue_records[1:]:
            writer.writerow(record.values())
    method = production_method()
    method["method_id"] = production_method_id()
    (output_dir / "method.json").write_text(json.dumps(method, indent=2, sort_keys=True) + "\n")
    metadata = {
        "schema": "kraken-core-nt-campaign-v1",
        "campaign": "kraken-core-nt-production",
        "rendered_at": datetime.now(timezone.utc).isoformat(),
        "source_manifest": str(manifest_path),
        "source_manifest_sha256": expected_manifest_sha256,
        "run_count": len(runs),
        "shard_count": shard_count,
        "method_id": production_method_id(),
        "database_id": method["database_id"],
        "database_lock_sha256": method["database_lock_sha256"],
        "container_sha256": method["container_sha256"],
        "assignment": "descending-base-count/ascending-accession to lowest-total/ascending-shard-id",
        "max_materialize": 4,
        "resources": {"cpus": 8, "memory_mb": 491520, "disk_kib": 524288000, "allowed_execute_duration_seconds": 86400},
        "retry_policy": {"automatic_retries": 0, "periodic_release": False, "per_run_resume": "strict validated commit triple"},
        "output_root": "/staging/groups/oconnor_group/32783/kraken-core-nt/production/kraken-2.1.5-577463de",
        "validated_smoke": {"primary_cluster": 594654, "independent_validation_cluster": 594759, "wall_seconds": 4804, "maximum_resident_memory_mib": 157620, "disk_kib": 336160223},
        "pilot_sequence": [["core-nt-001"], ["core-nt-002", "core-nt-003"], [f"core-nt-{i:03d}" for i in range(4, 8)]],
    }
    (output_dir / "run_metadata.json").write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n")
    template = repository_root / "condor/kraken-core-nt-project.sub.template"
    submit = template.read_text(encoding="utf-8")
    try:
        method_path = (output_dir / "method.json").resolve().relative_to(repository_root.resolve())
    except ValueError:
        method_path = (output_dir / "method.json").resolve()
    submit = submit.replace("@@METHOD_FILE@@", str(method_path)).replace(
        "@@QUEUE_FILE@@", str((output_dir / "queue.condor").resolve())
    )
    (output_dir / "map.sub").write_text(submit, encoding="utf-8")
    pilot_submit = submit.replace("max_materialize = 4", "max_materialize = 1").replace(
        "max_idle = 4", "max_idle = 1"
    ).replace(str((output_dir / "queue.condor").resolve()), str((output_dir / "pilot-001.condor").resolve()))
    (output_dir / "pilot-001.sub").write_text(pilot_submit, encoding="utf-8")
    remaining_submit = submit.replace("max_materialize = 4", "max_materialize = 1").replace(
        "max_idle = 4", "max_idle = 1"
    ).replace(
        str((output_dir / "queue.condor").resolve()),
        str((output_dir / "remaining-31.condor").resolve()),
    )
    (output_dir / "remaining-31.sub").write_text(remaining_submit, encoding="utf-8")
    return metadata
