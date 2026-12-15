"""Build deterministic mapper presets and resource-aware CHTC manifests."""

from __future__ import annotations

import csv
from dataclasses import asdict, dataclass
import math
from pathlib import Path
from typing import Mapping, Sequence

from .config import ResourceConfig
from .metadata import RunMetadata


GIB = 1024**3


@dataclass(frozen=True)
class PresetDecision:
    preset: str
    flag: str = ""


@dataclass(frozen=True)
class ResourceRequest:
    cpus: int
    memory_gb: int
    disk_kib: int
    flag: str = ""


@dataclass(frozen=True)
class ManifestRow:
    run_accession: str
    layout: str
    preset: str
    preset_flag: str
    cpus: int
    memory_mb: int
    disk_kib: int
    expected_bytes: int
    resource_flag: str
    metadata_status: str
    biosample_status: str
    platform: str
    instrument: str
    biosample: str
    bioproject: str
    submission: str
    submitter: str
    release_date: str
    organism: str
    sample_name: str
    source_name: str
    library_strategy: str
    library_source: str
    library_selection: str
    library_name: str
    spots: int | None
    bases: int | None
    average_bases_per_read: float | None
    references: str
    qualifying_alignment_count: int
    best_mapq: int
    max_aligned_bases: int


MANIFEST_FIELDS = tuple(ManifestRow.__dataclass_fields__)


def choose_preset(
    platform: str,
    instrument: str,
    library_text: str,
    average_bases_per_read: float | None,
) -> PresetDecision:
    """Choose a deterministic minimap2 preset from NCBI metadata."""
    normalized = platform.upper().replace(" ", "_")
    if any(token in normalized for token in ("ILLUMINA", "BGISEQ", "DNBSEQ")):
        return PresetDecision("sr")
    if "OXFORD_NANOPORE" in normalized or normalized == "ONT":
        return PresetDecision("map-ont")
    if "PACBIO" in normalized:
        context = f"{instrument} {library_text}".lower()
        return PresetDecision(
            "map-hifi" if "hifi" in context or "ccs" in context else "map-pb"
        )
    preset = (
        "sr"
        if average_bases_per_read is not None and average_bases_per_read <= 500
        else "map-ont"
    )
    return PresetDecision(preset, "platform_fallback")


def calculate_resources(
    reported_bytes: int | None, platform: str, config: ResourceConfig
) -> ResourceRequest:
    """Convert reported input size to conservative CHTC resources."""
    if reported_bytes is None or reported_bytes <= 0:
        return ResourceRequest(
            cpus=config.cpus,
            memory_gb=config.fallback_memory_gb,
            disk_kib=config.fallback_disk_gib * GIB // 1024,
            flag="size_fallback",
        )
    requested = reported_bytes * config.disk_multiplier + config.disk_overhead_gib * GIB
    minimum = config.disk_min_gib * GIB
    maximum = config.disk_max_gib * GIB
    flag = ""
    if requested < minimum:
        requested = minimum
    if requested > maximum:
        requested = maximum
        flag = "disk_clamped_max"
    if reported_bytes <= 25 * GIB:
        memory = config.memory_gb_tiers[0]
    elif reported_bytes <= 100 * GIB:
        memory = config.memory_gb_tiers[1]
    else:
        memory = config.memory_gb_tiers[-1]
    return ResourceRequest(
        cpus=config.cpus,
        memory_gb=memory,
        disk_kib=math.ceil(requested / 1024),
        flag=flag,
    )


def build_manifest(
    logan_rows: Sequence[Mapping[str, str]],
    metadata_rows: Sequence[RunMetadata],
    resources: ResourceConfig,
) -> list[ManifestRow]:
    """Join Logan evidence to metadata without dropping incomplete runs."""
    metadata = {row.run_accession: row for row in metadata_rows}
    if len(metadata) != len(metadata_rows):
        raise ValueError("duplicate metadata run accessions")
    result: list[ManifestRow] = []
    seen: set[str] = set()
    for logan in sorted(logan_rows, key=lambda row: row["run_accession"]):
        accession = logan["run_accession"]
        if accession in seen:
            raise ValueError(f"duplicate Logan run accession: {accession}")
        seen.add(accession)
        run = metadata.get(
            accession,
            RunMetadata(run_accession=accession, metadata_status="missing_runinfo"),
        )
        preset = choose_preset(
            run.platform,
            run.instrument,
            " ".join(
                (
                    run.library_strategy,
                    run.library_source,
                    run.library_selection,
                    run.library_name,
                )
            ),
            run.average_bases_per_read,
        )
        request = calculate_resources(run.reported_bytes, run.platform, resources)
        result.append(
            ManifestRow(
                run_accession=accession,
                layout=run.layout or "UNKNOWN",
                preset=preset.preset,
                preset_flag=preset.flag,
                cpus=request.cpus,
                memory_mb=request.memory_gb * 1024,
                disk_kib=request.disk_kib,
                expected_bytes=run.reported_bytes or 0,
                resource_flag=request.flag,
                metadata_status=run.metadata_status,
                biosample_status=run.biosample_status,
                platform=run.platform,
                instrument=run.instrument,
                biosample=run.biosample,
                bioproject=run.bioproject,
                submission=run.submission,
                submitter=run.submitter,
                release_date=run.release_date,
                organism=run.organism,
                sample_name=run.sample_name,
                source_name=run.source_name,
                library_strategy=run.library_strategy,
                library_source=run.library_source,
                library_selection=run.library_selection,
                library_name=run.library_name,
                spots=run.spots,
                bases=run.bases,
                average_bases_per_read=run.average_bases_per_read,
                references=logan["references"],
                qualifying_alignment_count=int(logan["qualifying_alignment_count"]),
                best_mapq=int(logan["best_mapq"]),
                max_aligned_bases=int(logan["max_aligned_bases"]),
            )
        )
    return result


def select_smoke_runs(rows: Sequence[ManifestRow]) -> list[ManifestRow]:
    """Select deterministic representatives of layouts, presets, and fallbacks."""
    selected: dict[str, ManifestRow] = {}
    for key in sorted({(row.preset, row.layout) for row in rows}):
        matches = [row for row in rows if (row.preset, row.layout) == key]
        row = min(matches, key=lambda value: value.run_accession)
        selected[row.run_accession] = row
    flagged = [
        row
        for row in rows
        if row.preset_flag
        or row.resource_flag
        or row.metadata_status != "ok"
        or row.biosample_status not in {"ok", "missing_attributes"}
    ]
    if flagged:
        row = min(flagged, key=lambda value: value.run_accession)
        selected[row.run_accession] = row
    if rows:
        row = max(rows, key=lambda value: (value.disk_kib, value.run_accession))
        selected[row.run_accession] = row
    return [selected[key] for key in sorted(selected)]


def write_manifest(rows: Sequence[ManifestRow], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=MANIFEST_FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)
