"""Reconcile project-wide EsViritu entries into compact comparison tables."""

from __future__ import annotations

import csv
from dataclasses import dataclass
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import tarfile
from typing import Iterable


PASSES = ("sensitivity", "host_filtered")
ENTRY_FIELDS = (
    "run_accession",
    "pass",
    "state",
    "archive",
    "archive_sha256",
    "message",
)
DENSITY_FIELDS = (
    "run_accession",
    "pass",
    "layout",
    "sample_ID",
    "Name",
    "Accession",
    "Assembly",
    "family",
    "genus",
    "species",
    "subspecies",
    "original_spots",
    "original_reads",
    "pass_filtered_reads",
    "distinct_normalized_templates",
    "read_assignments",
    "templates_per_million_original_spots",
    "assignments_per_million_original_reads",
    "assignments_per_million_pass_filtered_reads",
    "esviritu_rpkmf",
    "template_density_rank",
)
DAMAGE_FIELDS = (
    "run_accession",
    "pass",
    "entity_type",
    "entity_id",
    "screen",
    "end",
    "position",
    "reference_base",
    "read_base",
    "count",
    "opportunities",
    "frequency",
)


@dataclass(frozen=True)
class ProjectSummary:
    entries: int
    complete: int
    no_hits: int
    failed: int
    pending: int
    invalid: int
    density_rows: int
    damage_rows: int


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _read_json(path: Path) -> dict[str, object]:
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"JSON object required: {path}")
    return value


def _read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    required = {"run_accession", "layout", "original_spots", "original_reads", "base_count"}
    if not rows or not required <= set(rows[0]):
        raise ValueError("project manifest lacks required fields")
    seen: set[str] = set()
    for row in rows:
        run = row["run_accession"]
        if run in seen:
            raise ValueError(f"duplicate manifest run: {run}")
        seen.add(run)
        for field in ("original_spots", "original_reads", "base_count"):
            if not row[field].isdigit() or int(row[field]) <= 0:
                raise ValueError(f"invalid manifest {field} for {run}")
    return sorted(rows, key=lambda row: row["run_accession"])


def _tar_tables(
    archive: Path, run: str, pass_name: str
) -> tuple[dict[str, object], list[dict[str, str]], list[dict[str, str]], list[dict[str, str]]]:
    sample = f"{run}_{pass_name}"
    wanted = {
        "manifest": f"{sample}/manifest.json",
        "detection": f"{sample}/{sample}.detected_virus.info.tsv",
        "accession": f"{sample}/damage/raw/accession-summary.tsv",
        "raw": f"{sample}/damage/raw/terminal-substitutions.tsv",
        "deduplicated": f"{sample}/damage/coordinate_deduplicated/terminal-substitutions.tsv",
    }
    with tarfile.open(archive, "r:gz") as handle:
        members = handle.getmembers()
        names: list[str] = []
        by_name: dict[str, tarfile.TarInfo] = {}
        for member in members:
            path = PurePosixPath(member.name)
            if path.is_absolute() or ".." in path.parts or not (member.isfile() or member.isdir()):
                raise ValueError(f"unsafe archive member in {archive}: {member.name}")
            name = str(path).rstrip("/")
            names.append(name)
            by_name[name] = member
        if len(names) != len(set(names)):
            raise ValueError(f"duplicate archive member in {archive}")
        missing = set(wanted.values()).difference(by_name)
        if missing:
            raise ValueError(f"archive lacks compact summary members: {sorted(missing)}")

        def text(label: str) -> str:
            stream = handle.extractfile(by_name[wanted[label]])
            if stream is None:
                raise ValueError(f"unreadable {label} member in {archive}")
            return stream.read().decode("utf-8")

        manifest = json.loads(text("manifest"))
        if not isinstance(manifest, dict):
            raise ValueError(f"archive manifest is not an object: {archive}")

        def table(label: str) -> list[dict[str, str]]:
            return list(csv.DictReader(io.StringIO(text(label)), delimiter="\t"))

        detection = table("detection")
        accessions = table("accession")
        damage = table("raw") + table("deduplicated")
    return manifest, detection, accessions, damage


def _format_rate(numerator: int, denominator: int) -> str:
    if denominator <= 0:
        raise ValueError("density denominator must be positive")
    return f"{numerator * 1_000_000 / denominator:.6f}"


def _write_tsv(path: Path, fields: tuple[str, ...], rows: Iterable[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def summarize_project(manifest: Path, results_root: Path, output_dir: Path) -> ProjectSummary:
    """Read compact archive members only and write reconciled study-wide tables."""
    manifest_rows = _read_manifest(manifest)
    entry_rows: list[dict[str, object]] = []
    density_rows: list[dict[str, object]] = []
    damage_rows: list[dict[str, object]] = []
    density_identities: set[tuple[str, str, str, str]] = set()

    for manifest_row in manifest_rows:
        run = manifest_row["run_accession"]
        run_marker_path = results_root / f"{run}.esviritu-project.status.json"
        run_marker = _read_json(run_marker_path) if run_marker_path.is_file() else {}
        for pass_name in PASSES:
            status_path = results_root / f"{run}.{pass_name}.status.json"
            archive = results_root / f"{run}.{pass_name}.esviritu-lge.tar.gz"
            checksum = Path(f"{archive}.sha256")
            if not status_path.is_file():
                state = (
                    "read_length_ineligible"
                    if run_marker.get("state") == "read_length_ineligible"
                    else "pending"
                )
                entry_rows.append(
                    {
                        "run_accession": run,
                        "pass": pass_name,
                        "state": state,
                        "archive": "",
                        "archive_sha256": "",
                        "message": "entry status is absent",
                    }
                )
                continue
            try:
                status = _read_json(status_path)
            except (OSError, json.JSONDecodeError, ValueError) as exc:
                entry_rows.append(
                    {
                        "run_accession": run,
                        "pass": pass_name,
                        "state": "invalid",
                        "archive": "",
                        "archive_sha256": "",
                        "message": str(exc),
                    }
                )
                continue
            state = str(status.get("state", "invalid"))
            if state not in {"complete", "no_hits"}:
                entry_rows.append(
                    {
                        "run_accession": run,
                        "pass": pass_name,
                        "state": state if state in {"failed", "read_length_ineligible"} else "invalid",
                        "archive": str(status.get("archive", "")),
                        "archive_sha256": str(status.get("archive_sha256", "")),
                        "message": "entry is not complete",
                    }
                )
                continue
            try:
                checksum_fields = checksum.read_text(encoding="utf-8").split()
                digest = _sha256(archive)
                if (
                    checksum_fields != [digest, archive.name]
                    or status.get("archive") != archive.name
                    or status.get("archive_sha256") != digest
                ):
                    raise ValueError("archive checksum/status disagreement")
                archived_manifest, detections, accessions, damage = _tar_tables(
                    archive, run, pass_name
                )
                if (
                    archived_manifest.get("run_accession") != run
                    or archived_manifest.get("pass") != pass_name
                    or archived_manifest.get("state") != state
                ):
                    raise ValueError("archive identity disagreement")
                denominators = archived_manifest.get("denominators")
                expected_denominators = {
                    "original_spots": int(manifest_row["original_spots"]),
                    "original_reads": int(manifest_row["original_reads"]),
                    "base_count": int(manifest_row["base_count"]),
                }
                if denominators != expected_denominators:
                    raise ValueError(f"denominator disagreement for {run} {pass_name}")
            except (OSError, tarfile.TarError, json.JSONDecodeError, UnicodeDecodeError, ValueError) as exc:
                if "denominator" in str(exc):
                    raise
                entry_rows.append(
                    {
                        "run_accession": run,
                        "pass": pass_name,
                        "state": "invalid",
                        "archive": archive.name,
                        "archive_sha256": str(status.get("archive_sha256", "")),
                        "message": str(exc),
                    }
                )
                continue

            entry_rows.append(
                {
                    "run_accession": run,
                    "pass": pass_name,
                    "state": state,
                    "archive": archive.name,
                    "archive_sha256": status["archive_sha256"],
                    "message": "validated",
                }
            )
            template_counts: dict[str, int] = {}
            for row in accessions:
                if row.get("screen") != "raw":
                    continue
                accession = row.get("accession", "")
                if accession in template_counts:
                    raise ValueError(f"duplicate accession damage row for {run} {pass_name} {accession}")
                template_counts[accession] = int(row["distinct_templates"])
            if state == "no_hits" and detections:
                raise ValueError(f"no-hit entry contains detection rows: {run} {pass_name}")
            for row in detections:
                identity = (run, pass_name, row["Assembly"], row["Accession"])
                if identity in density_identities:
                    raise ValueError(f"duplicate density entry identity: {identity}")
                density_identities.add(identity)
                templates = template_counts.get(row["Accession"], 0)
                assignments = int(row["read_count"])
                filtered_reads = int(row["filtered_reads_in_sample"])
                density_rows.append(
                    {
                        "run_accession": run,
                        "pass": pass_name,
                        "layout": manifest_row["layout"],
                        **row,
                        "original_spots": manifest_row["original_spots"],
                        "original_reads": manifest_row["original_reads"],
                        "pass_filtered_reads": str(filtered_reads),
                        "distinct_normalized_templates": str(templates),
                        "read_assignments": str(assignments),
                        "templates_per_million_original_spots": _format_rate(
                            templates, int(manifest_row["original_spots"])
                        ),
                        "assignments_per_million_original_reads": _format_rate(
                            assignments, int(manifest_row["original_reads"])
                        ),
                        "assignments_per_million_pass_filtered_reads": _format_rate(
                            assignments, filtered_reads
                        ),
                        "esviritu_rpkmf": row["RPKMF"],
                    }
                )
            for row in damage:
                damage_rows.append({"run_accession": run, "pass": pass_name, **row})

    grouped: dict[tuple[str, str, str], list[dict[str, object]]] = {}
    for row in density_rows:
        grouped.setdefault(
            (str(row["pass"]), str(row["Accession"]), str(row["Assembly"])), []
        ).append(row)
    for rows in grouped.values():
        previous: float | None = None
        rank = 0
        for index, row in enumerate(
            sorted(
                rows,
                key=lambda item: (
                    -float(item["templates_per_million_original_spots"]),
                    str(item["run_accession"]),
                ),
            ),
            start=1,
        ):
            value = float(row["templates_per_million_original_spots"])
            if previous is None or value != previous:
                rank = index
            row["template_density_rank"] = str(rank)
            previous = value

    entry_rows.sort(key=lambda row: (str(row["run_accession"]), str(row["pass"])))
    density_rows.sort(
        key=lambda row: (
            str(row["pass"]), str(row["Assembly"]), str(row["Accession"]), str(row["run_accession"])
        )
    )
    damage_rows.sort(
        key=lambda row: (
            str(row["run_accession"]),
            str(row["pass"]),
            str(row["screen"]),
            str(row["entity_type"]),
            str(row["entity_id"]),
            int(row["position"]),
            str(row["end"]),
            str(row["reference_base"]),
            str(row["read_base"]),
        )
    )
    _write_tsv(output_dir / "entry-status.tsv", ENTRY_FIELDS, entry_rows)
    _write_tsv(output_dir / "virus-density.tsv", DENSITY_FIELDS, density_rows)
    _write_tsv(output_dir / "damage-summary.tsv", DAMAGE_FIELDS, damage_rows)
    counts = {state: sum(row["state"] == state for row in entry_rows) for state in ("complete", "no_hits", "failed", "pending", "invalid")}
    return ProjectSummary(
        entries=len(entry_rows),
        complete=counts["complete"],
        no_hits=counts["no_hits"],
        failed=counts["failed"],
        pending=counts["pending"],
        invalid=counts["invalid"],
        density_rows=len(density_rows),
        damage_rows=len(damage_rows),
    )
