"""Freeze and resource the PRJEB76548 project-wide EsViritu manifest."""

from __future__ import annotations

import csv
from dataclasses import asdict, dataclass
import math
from pathlib import Path
import tomllib
from typing import Mapping, Sequence


GIB = 1024**3
EXPECTED_PROJECT = "PRJEB76548"
EXPECTED_RUNS = 768


@dataclass(frozen=True)
class ProjectResourcePolicy:
    cpus: int = 4
    memory_gb: int = 24
    large_memory_gb: int = 24
    large_fastq_bytes: int = 5 * GIB
    min_disk_gib: int = 30
    fallback_disk_gib: int = 100
    fixed_overhead_gib: int = 10
    headroom_percent: int = 25


def load_project_resource_policy(path: Path) -> ProjectResourcePolicy:
    """Load the dedicated EsViritu project resource policy from workflow TOML."""
    with path.open("rb") as handle:
        raw = tomllib.load(handle).get("esviritu_project_resources")
    if not isinstance(raw, dict):
        raise ValueError("missing esviritu_project_resources configuration")
    try:
        policy = ProjectResourcePolicy(
            cpus=int(raw["cpus"]),
            memory_gb=int(raw["memory_gb"]),
            large_memory_gb=int(raw["large_memory_gb"]),
            large_fastq_bytes=int(raw["large_fastq_gib"]) * GIB,
            min_disk_gib=int(raw["min_disk_gib"]),
            fallback_disk_gib=int(raw["fallback_disk_gib"]),
            fixed_overhead_gib=int(raw["fixed_overhead_gib"]),
            headroom_percent=int(raw["headroom_percent"]),
        )
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError("invalid esviritu_project_resources configuration") from exc
    if any(value <= 0 for value in policy.__dict__.values()):
        raise ValueError("EsViritu project resource values must be positive")
    if policy.memory_gb > policy.large_memory_gb:
        raise ValueError("memory_gb cannot exceed large_memory_gb")
    return policy


@dataclass(frozen=True)
class ENARun:
    run_accession: str
    study_accession: str
    secondary_study_accession: str
    sample_accession: str
    secondary_sample_accession: str
    experiment_accession: str
    observed_layout: str
    library_strategy: str
    library_source: str
    library_selection: str
    instrument_platform: str
    instrument_model: str
    read_count: int
    base_count: int
    fastq_bytes: int | None
    fastq_ftp: str


@dataclass(frozen=True)
class ProjectResourceRequest:
    cpus: int
    memory_mb: int
    disk_kib: int
    estimated_uncompressed_fastq_bytes: int
    estimated_two_pass_work_bytes: int
    estimated_two_archive_bytes: int
    estimated_markdup_scratch_bytes: int
    resource_flag: str = "ok"


@dataclass(frozen=True)
class ProjectEsVirituRun:
    run_accession: str
    study_accession: str
    secondary_study_accession: str
    sample_accession: str
    secondary_sample_accession: str
    experiment_accession: str
    layout: str
    observed_layout: str
    library_strategy: str
    library_source: str
    library_selection: str
    instrument_platform: str
    instrument_model: str
    original_spots: int
    original_reads: int
    base_count: int
    average_read_length: float
    reported_fastq_bytes: int | None
    fastq_ftp: str
    cpus: int
    memory_mb: int
    disk_kib: int
    estimated_uncompressed_fastq_bytes: int
    estimated_two_pass_work_bytes: int
    estimated_two_archive_bytes: int
    estimated_markdup_scratch_bytes: int
    resource_flag: str


MANIFEST_FIELDS = tuple(ProjectEsVirituRun.__dataclass_fields__)


def _required_text(row: Mapping[str, str], field: str) -> str:
    value = row.get(field, "").strip()
    if not value:
        raise ValueError(f"missing {field}")
    return value


def _positive_int(row: Mapping[str, str], field: str) -> int:
    value = _required_text(row, field)
    try:
        parsed = int(value)
    except ValueError as exc:
        raise ValueError(f"invalid {field}: {value!r}") from exc
    if parsed <= 0:
        raise ValueError(f"{field} must be positive")
    return parsed


def _fastq_bytes(value: str) -> int | None:
    value = value.strip()
    if not value:
        return None
    try:
        parts = [int(item) for item in value.split(";")]
    except ValueError as exc:
        raise ValueError(f"invalid fastq_bytes: {value!r}") from exc
    if not parts or any(item <= 0 for item in parts):
        raise ValueError("fastq_bytes entries must be positive")
    return sum(parts)


def parse_ena_rows(rows: Sequence[Mapping[str, str]]) -> list[ENARun]:
    """Parse the frozen ENA Portal rows without silently filling metadata."""
    parsed: list[ENARun] = []
    for row in rows:
        parsed.append(
            ENARun(
                run_accession=_required_text(row, "run_accession"),
                study_accession=_required_text(row, "study_accession"),
                secondary_study_accession=_required_text(
                    row, "secondary_study_accession"
                ),
                sample_accession=_required_text(row, "sample_accession"),
                secondary_sample_accession=_required_text(
                    row, "secondary_sample_accession"
                ),
                experiment_accession=_required_text(row, "experiment_accession"),
                observed_layout=_required_text(row, "library_layout").upper(),
                library_strategy=_required_text(row, "library_strategy"),
                library_source=_required_text(row, "library_source"),
                library_selection=_required_text(row, "library_selection"),
                instrument_platform=_required_text(row, "instrument_platform"),
                instrument_model=_required_text(row, "instrument_model"),
                read_count=_positive_int(row, "read_count"),
                base_count=_positive_int(row, "base_count"),
                fastq_bytes=_fastq_bytes(row.get("fastq_bytes", "")),
                fastq_ftp=_required_text(row, "fastq_ftp"),
            )
        )
    return parsed


def calculate_project_resources(
    run: ENARun, policy: ProjectResourcePolicy
) -> ProjectResourceRequest:
    """Estimate peak scratch for download, FASTQ, two passes, archives, and markdup."""
    if run.fastq_bytes is None:
        return ProjectResourceRequest(
            cpus=policy.cpus,
            memory_mb=policy.large_memory_gb * 1024,
            disk_kib=policy.fallback_disk_gib * GIB // 1024,
            estimated_uncompressed_fastq_bytes=run.base_count * 3,
            estimated_two_pass_work_bytes=run.base_count * 6,
            estimated_two_archive_bytes=0,
            estimated_markdup_scratch_bytes=run.base_count * 6,
            resource_flag="fastq_size_fallback",
        )

    expanded = max(run.fastq_bytes * 4, run.base_count * 3)
    two_passes = 2 * expanded
    two_archives = 2 * run.fastq_bytes
    markdup = 2 * expanded
    subtotal = (
        run.fastq_bytes
        + expanded
        + two_passes
        + two_archives
        + markdup
        + policy.fixed_overhead_gib * GIB
    )
    requested = math.ceil(subtotal * (100 + policy.headroom_percent) / 100)
    requested_gib = max(policy.min_disk_gib, math.ceil(requested / GIB))
    memory_gb = (
        policy.large_memory_gb
        if run.fastq_bytes > policy.large_fastq_bytes
        else policy.memory_gb
    )
    return ProjectResourceRequest(
        cpus=policy.cpus,
        memory_mb=memory_gb * 1024,
        disk_kib=requested_gib * GIB // 1024,
        estimated_uncompressed_fastq_bytes=expanded,
        estimated_two_pass_work_bytes=two_passes,
        estimated_two_archive_bytes=two_archives,
        estimated_markdup_scratch_bytes=markdup,
    )


def _normalize_layout(layout: str, allow_unknown_layout: bool) -> tuple[str, int]:
    if layout == "SINGLE":
        return "SE", 1
    if layout == "PAIRED":
        return "PE", 2
    if allow_unknown_layout:
        return "UNKNOWN", 1
    raise ValueError(f"unknown layout: {layout!r}")


def build_project_manifest(
    rows: Sequence[ENARun],
    resources: ProjectResourcePolicy,
    *,
    expected_runs: int = EXPECTED_RUNS,
    allow_unknown_layout: bool = False,
) -> list[ProjectEsVirituRun]:
    """Validate exact project scope and build a deterministic run manifest."""
    if len(rows) != expected_runs:
        raise ValueError(f"project manifest must contain exactly {expected_runs} runs")
    seen: set[str] = set()
    result: list[ProjectEsVirituRun] = []
    for run in sorted(rows, key=lambda item: item.run_accession):
        if run.run_accession in seen:
            raise ValueError(f"duplicate run accession: {run.run_accession}")
        seen.add(run.run_accession)
        if run.study_accession != EXPECTED_PROJECT:
            raise ValueError(
                f"run {run.run_accession} is not in {EXPECTED_PROJECT}: "
                f"{run.study_accession}"
            )
        if run.read_count <= 0:
            raise ValueError(f"read_count must be positive for {run.run_accession}")
        if run.base_count <= 0:
            raise ValueError(f"base_count must be positive for {run.run_accession}")
        layout, reads_per_spot = _normalize_layout(
            run.observed_layout, allow_unknown_layout
        )
        if run.read_count % reads_per_spot:
            raise ValueError(
                f"read_count is incompatible with {run.observed_layout}: "
                f"{run.run_accession}"
            )
        request = calculate_project_resources(run, resources)
        result.append(
            ProjectEsVirituRun(
                run_accession=run.run_accession,
                study_accession=run.study_accession,
                secondary_study_accession=run.secondary_study_accession,
                sample_accession=run.sample_accession,
                secondary_sample_accession=run.secondary_sample_accession,
                experiment_accession=run.experiment_accession,
                layout=layout,
                observed_layout=run.observed_layout,
                library_strategy=run.library_strategy,
                library_source=run.library_source,
                library_selection=run.library_selection,
                instrument_platform=run.instrument_platform,
                instrument_model=run.instrument_model,
                original_spots=run.read_count // reads_per_spot,
                original_reads=run.read_count,
                base_count=run.base_count,
                average_read_length=run.base_count / run.read_count,
                reported_fastq_bytes=run.fastq_bytes,
                fastq_ftp=run.fastq_ftp,
                cpus=request.cpus,
                memory_mb=request.memory_mb,
                disk_kib=request.disk_kib,
                estimated_uncompressed_fastq_bytes=(
                    request.estimated_uncompressed_fastq_bytes
                ),
                estimated_two_pass_work_bytes=request.estimated_two_pass_work_bytes,
                estimated_two_archive_bytes=request.estimated_two_archive_bytes,
                estimated_markdup_scratch_bytes=(
                    request.estimated_markdup_scratch_bytes
                ),
                resource_flag=request.resource_flag,
            )
        )
    return result


def write_project_manifest(rows: Sequence[ProjectEsVirituRun], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=MANIFEST_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)
