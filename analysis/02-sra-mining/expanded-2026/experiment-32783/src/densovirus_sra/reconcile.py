"""Reconcile expected SRA runs with small staged completion artifacts."""

from __future__ import annotations

import csv
from dataclasses import asdict, dataclass
import json
from pathlib import Path
from typing import Mapping, Sequence


@dataclass(frozen=True)
class RunArtifacts:
    run_accession: str
    status: str = ""
    reference_sha256: str = ""
    bam_sha256: str = ""
    checksum_sha256: str = ""
    checksum_filename: str = ""
    bam_exists: bool = False
    index_exists: bool = False
    metrics_exists: bool = False
    partial_exists: bool = False
    bam_path: str = ""
    metrics: Mapping[str, str] | None = None
    parse_error: str = ""


@dataclass(frozen=True)
class ReconciliationRow:
    run_accession: str
    category: str
    reason: str
    bam_path: str = ""
    bam_sha256: str = ""
    distinct_mapped_templates: int | None = None
    alignment_records: int | None = None
    primary_alignments: int | None = None
    secondary_alignments: int | None = None
    supplementary_alignments: int | None = None
    multi_reference_templates: int | None = None
    templates_by_reference: str = ""


RECONCILIATION_FIELDS = tuple(ReconciliationRow.__dataclass_fields__)
CATEGORY_ORDER = ("complete", "zero_hit", "pending", "missing", "failed", "stale", "invalid")


@dataclass(frozen=True)
class Reconciliation:
    rows: tuple[ReconciliationRow, ...]

    @property
    def by_category(self) -> dict[str, tuple[str, ...]]:
        result: dict[str, tuple[str, ...]] = {}
        for category in CATEGORY_ORDER:
            runs = tuple(
                sorted(row.run_accession for row in self.rows if row.category == category)
            )
            if runs:
                result[category] = runs
        return result


def _run_accession(expected: object) -> str:
    if isinstance(expected, Mapping):
        return str(expected["run_accession"])
    return str(getattr(expected, "run_accession"))


def _metric_values(artifact: RunArtifacts) -> dict[str, int | str] | None:
    metrics = artifact.metrics or {}
    integer_fields = (
        "distinct_mapped_templates",
        "alignment_records",
        "primary_alignments",
        "secondary_alignments",
        "supplementary_alignments",
        "multi_reference_templates",
    )
    try:
        values: dict[str, int | str] = {
            field: int(metrics[field]) for field in integer_fields
        }
    except (KeyError, TypeError, ValueError):
        return None
    values["templates_by_reference"] = metrics.get("templates_by_reference", "")
    return values


def reconcile(
    expected: Sequence[object],
    artifacts: Sequence[RunArtifacts],
    reference_sha256: str,
    *,
    allow_pending: bool = False,
) -> Reconciliation:
    """Place every expected run into exactly one deterministic category."""

    expected_runs = [_run_accession(item) for item in expected]
    if len(expected_runs) != len(set(expected_runs)):
        raise ValueError("expected runs contain duplicate accessions")
    by_run: dict[str, list[RunArtifacts]] = {}
    for artifact in artifacts:
        by_run.setdefault(artifact.run_accession, []).append(artifact)

    rows: list[ReconciliationRow] = []
    for run in sorted(expected_runs):
        matches = by_run.get(run, [])
        if not matches:
            category = "pending" if allow_pending else "missing"
            reason = "not_submitted" if allow_pending else "missing_status"
            rows.append(ReconciliationRow(run, category, reason))
            continue
        if len(matches) > 1:
            rows.append(ReconciliationRow(run, "invalid", "duplicate_status"))
            continue
        artifact = matches[0]
        if artifact.partial_exists:
            rows.append(ReconciliationRow(run, "invalid", "partial_artifact"))
            continue
        if artifact.parse_error:
            rows.append(ReconciliationRow(run, "invalid", artifact.parse_error))
            continue
        if artifact.status == "failed":
            rows.append(ReconciliationRow(run, "failed", "worker_failed"))
            continue
        if artifact.status != "success":
            rows.append(ReconciliationRow(run, "invalid", "invalid_status"))
            continue
        if artifact.reference_sha256 != reference_sha256:
            rows.append(ReconciliationRow(run, "stale", "reference_checksum_mismatch"))
            continue
        if not artifact.bam_exists:
            rows.append(ReconciliationRow(run, "invalid", "missing_bam"))
            continue
        if not artifact.index_exists:
            rows.append(ReconciliationRow(run, "invalid", "missing_index"))
            continue
        if not artifact.metrics_exists:
            rows.append(ReconciliationRow(run, "invalid", "missing_metrics"))
            continue
        if (
            not artifact.bam_sha256
            or artifact.bam_sha256 != artifact.checksum_sha256
            or artifact.checksum_filename != f"{run}.mapped.bam"
        ):
            rows.append(ReconciliationRow(run, "invalid", "bam_checksum_mismatch"))
            continue
        metrics = _metric_values(artifact)
        if metrics is None:
            rows.append(ReconciliationRow(run, "invalid", "invalid_metrics"))
            continue
        template_count = int(metrics["distinct_mapped_templates"])
        category = "zero_hit" if template_count == 0 else "complete"
        rows.append(
            ReconciliationRow(
                run_accession=run,
                category=category,
                reason="validated",
                bam_path=artifact.bam_path,
                bam_sha256=artifact.bam_sha256,
                distinct_mapped_templates=template_count,
                alignment_records=int(metrics["alignment_records"]),
                primary_alignments=int(metrics["primary_alignments"]),
                secondary_alignments=int(metrics["secondary_alignments"]),
                supplementary_alignments=int(metrics["supplementary_alignments"]),
                multi_reference_templates=int(metrics["multi_reference_templates"]),
                templates_by_reference=str(metrics["templates_by_reference"]),
            )
        )
    return Reconciliation(tuple(rows))


def _read_checksum(path: Path) -> tuple[str, str]:
    try:
        fields = path.read_text(encoding="utf-8").strip().split()
    except OSError:
        return "", ""
    if len(fields) != 2:
        return "", ""
    return fields[0], fields[1].lstrip("*")


def _read_metrics(path: Path) -> tuple[Mapping[str, str] | None, str]:
    try:
        with path.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
    except (OSError, csv.Error):
        return None, "invalid_metrics"
    if len(rows) != 1:
        return None, "invalid_metrics"
    return rows[0], ""


def read_staging_artifacts(
    staging_root: Path, expected_runs: Sequence[str]
) -> list[RunArtifacts]:
    """Read status, metrics, and checksum text plus artifact existence only."""

    if not staging_root.is_dir():
        return []
    partial_runs = {
        path.name.split(".", 1)[0]
        for path in staging_root.iterdir()
        if ".tmp." in path.name or path.name.endswith(".partial")
    }
    artifacts: list[RunArtifacts] = []
    status_runs: set[str] = set()
    for status_path in sorted(staging_root.glob("*.status.json")):
        run = status_path.name.removesuffix(".status.json")
        status_runs.add(run)
        parse_error = ""
        try:
            status = json.loads(status_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            status = {}
            parse_error = "invalid_status_json"
        bam = staging_root / f"{run}.mapped.bam"
        index = staging_root / f"{run}.mapped.bam.bai"
        metrics_path = staging_root / f"{run}.metrics.tsv"
        checksum_path = staging_root / f"{run}.mapped.bam.sha256"
        checksum_sha256, checksum_filename = _read_checksum(checksum_path)
        metrics, metrics_error = _read_metrics(metrics_path)
        if metrics_path.exists() and metrics_error:
            parse_error = parse_error or metrics_error
        artifacts.append(
            RunArtifacts(
                run_accession=run,
                status=str(status.get("status", "")),
                reference_sha256=str(status.get("reference_sha256", "")),
                bam_sha256=str(status.get("bam_sha256", "")),
                checksum_sha256=checksum_sha256,
                checksum_filename=checksum_filename,
                bam_exists=bam.is_file(),
                index_exists=index.is_file() and index.stat().st_size > 0,
                metrics_exists=metrics_path.is_file(),
                partial_exists=run in partial_runs,
                bam_path=str(bam),
                metrics=metrics,
                parse_error=parse_error,
            )
        )
    for run in sorted(set(expected_runs) & partial_runs - status_runs):
        artifacts.append(RunArtifacts(run_accession=run, partial_exists=True))
    return artifacts


def write_reconciliation(result: Reconciliation, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=RECONCILIATION_FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in result.rows:
            values = asdict(row)
            values["templates_by_reference"] = values["templates_by_reference"] or "-"
            writer.writerow(values)


def read_reconciliation(path: Path) -> Reconciliation:
    integer_fields = {
        "distinct_mapped_templates",
        "alignment_records",
        "primary_alignments",
        "secondary_alignments",
        "supplementary_alignments",
        "multi_reference_templates",
    }
    rows: list[ReconciliationRow] = []
    with path.open(encoding="utf-8", newline="") as handle:
        for raw in csv.DictReader(handle, delimiter="\t"):
            values: dict[str, object] = dict(raw)
            if values["templates_by_reference"] == "-":
                values["templates_by_reference"] = ""
            for field in integer_fields:
                values[field] = int(raw[field]) if raw[field] else None
            rows.append(ReconciliationRow(**values))
    return Reconciliation(tuple(rows))
