"""Normalize and compare compact EsViritu reports across analysis passes."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


DEFAULT_RUNS = ("ERR13760299", "ERR13760302")
PASSES = ("sensitivity", "host_filtered")

SUMMARY_FIELDS = (
    "run_accession",
    "pass",
    "sample_ID",
    "filtered_reads_in_sample",
    "Name",
    "Accession",
    "Assembly",
    "Asm_length",
    "family",
    "genus",
    "species",
    "subspecies",
    "read_count",
    "covered_bases",
    "breadth_percent",
    "mean_coverage",
    "avg_read_identity",
    "consensus_ref_identity",
    "RPKMF",
)

COMPARISON_FIELDS = (
    "run_accession",
    "Assembly",
    "Name",
    "Accession",
    "Asm_length",
    "family",
    "genus",
    "species",
    "subspecies",
    "sensitivity_read_count",
    "host_filtered_read_count",
    "read_retention_fraction",
    "sensitivity_covered_bases",
    "host_filtered_covered_bases",
    "host_filtered_breadth_percent",
    "host_filtered_avg_read_identity",
    "host_filtered_consensus_ref_identity",
    "comparison_status",
)


@dataclass(frozen=True)
class EsvirituSummary:
    pass_tables: int
    summary_rows: int
    candidate_rows: int


def _format_ratio(numerator: int, denominator: int) -> str:
    if denominator == 0:
        return "0.000000"
    return f"{numerator / denominator:.6f}"


def _format_percent(numerator: int, denominator: int) -> str:
    if denominator == 0:
        return "0.000000"
    return f"{100 * numerator / denominator:.6f}"


def _validate_scientific_row(path: Path, row: dict[str, str]) -> None:
    integer_fields = ("filtered_reads_in_sample", "Asm_length", "read_count", "covered_bases")
    integers: dict[str, int] = {}
    for field in integer_fields:
        try:
            value = int(row[field])
        except ValueError as exc:
            raise ValueError(f"{path}: {field} is not an integer: {row[field]!r}") from exc
        if value < 0 or (field == "Asm_length" and value == 0):
            raise ValueError(f"{path}: {field} has invalid value {value}")
        integers[field] = value
    if integers["covered_bases"] > integers["Asm_length"]:
        raise ValueError(
            f"{path}: covered_bases {integers['covered_bases']} exceeds "
            f"Asm_length {integers['Asm_length']}"
        )

    for field in ("mean_coverage", "avg_read_identity", "consensus_ref_identity", "RPKMF"):
        try:
            value = float(row[field])
        except ValueError as exc:
            raise ValueError(f"{path}: {field} is not numeric: {row[field]!r}") from exc
        if value < 0:
            raise ValueError(f"{path}: {field} has negative value {value}")
        if field in {"avg_read_identity", "consensus_ref_identity"} and value > 1:
            raise ValueError(f"{path}: {field} exceeds 1: {value}")


def _read_pass_table(raw_root: Path, run: str, pass_name: str) -> list[dict[str, str]]:
    path = (
        raw_root
        / run
        / pass_name
        / f"{run}_{pass_name}.detected_virus.info.tsv"
    )
    if not path.is_file():
        raise FileNotFoundError(f"missing {pass_name} EsViritu table for {run}: {path}")

    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "sample_ID",
            "filtered_reads_in_sample",
            "Name",
            "Accession",
            "Assembly",
            "Asm_length",
            "family",
            "genus",
            "species",
            "subspecies",
            "read_count",
            "covered_bases",
            "mean_coverage",
            "avg_read_identity",
            "consensus_ref_identity",
            "RPKMF",
        }
        missing = required.difference(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path} lacks required columns: {sorted(missing)}")
        rows = list(reader)
    for row in rows:
        _validate_scientific_row(path, row)
    return rows


def _write_tsv(path: Path, fields: Iterable[str], rows: Iterable[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=tuple(fields),
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def summarize_esviritu_results(
    raw_root: Path,
    summary_path: Path,
    comparison_path: Path,
    *,
    expected_runs: tuple[str, ...] = DEFAULT_RUNS,
) -> EsvirituSummary:
    """Write a normalized four-pass table and sensitivity/host-filter comparison."""

    normalized: list[dict[str, str]] = []
    by_pass: dict[tuple[str, str], dict[str, dict[str, str]]] = {}

    for run in expected_runs:
        for pass_name in PASSES:
            table_rows = _read_pass_table(raw_root, run, pass_name)
            indexed: dict[str, dict[str, str]] = {}
            for row in table_rows:
                assembly = row["Assembly"]
                if assembly in indexed:
                    raise ValueError(
                        f"duplicate assembly {assembly!r} in {run} {pass_name} table"
                    )
                indexed[assembly] = row
                normalized.append(
                    {
                        "run_accession": run,
                        "pass": pass_name,
                        **row,
                        "breadth_percent": _format_percent(
                            int(row["covered_bases"]), int(row["Asm_length"])
                        ),
                    }
                )
            by_pass[(run, pass_name)] = indexed

    comparison: list[dict[str, str]] = []
    for run in expected_runs:
        sensitivity = by_pass[(run, "sensitivity")]
        host_filtered = by_pass[(run, "host_filtered")]
        for assembly in sorted(set(sensitivity).union(host_filtered)):
            sensitive_row = sensitivity.get(assembly)
            host_row = host_filtered.get(assembly)
            representative = host_row or sensitive_row
            assert representative is not None
            if sensitive_row and host_row:
                stable_fields = (
                    "Name",
                    "Accession",
                    "Asm_length",
                    "family",
                    "genus",
                    "species",
                    "subspecies",
                )
                changed = [
                    field
                    for field in stable_fields
                    if sensitive_row[field] != host_row[field]
                ]
                if changed:
                    raise ValueError(
                        f"assembly metadata changed between passes for {run} {assembly}: "
                        f"{', '.join(changed)}"
                    )
            sensitive_reads = int(sensitive_row["read_count"]) if sensitive_row else 0
            host_reads = int(host_row["read_count"]) if host_row else 0
            if sensitive_row and host_row:
                comparison_status = "retained"
                retention_fraction = _format_ratio(host_reads, sensitive_reads)
            elif sensitive_row:
                comparison_status = "removed"
                retention_fraction = "0.000000"
            else:
                comparison_status = "host_only"
                retention_fraction = ""
            comparison.append(
                {
                    "run_accession": run,
                    "Assembly": assembly,
                    "Name": representative["Name"],
                    "Accession": representative["Accession"],
                    "Asm_length": representative["Asm_length"],
                    "family": representative["family"],
                    "genus": representative["genus"],
                    "species": representative["species"],
                    "subspecies": representative["subspecies"],
                    "sensitivity_read_count": str(sensitive_reads),
                    "host_filtered_read_count": str(host_reads),
                    "read_retention_fraction": retention_fraction,
                    "sensitivity_covered_bases": (
                        sensitive_row["covered_bases"] if sensitive_row else "0"
                    ),
                    "host_filtered_covered_bases": (
                        host_row["covered_bases"] if host_row else "0"
                    ),
                    "host_filtered_breadth_percent": (
                        _format_percent(
                            int(host_row["covered_bases"]), int(host_row["Asm_length"])
                        )
                        if host_row
                        else "0.000000"
                    ),
                    "host_filtered_avg_read_identity": (
                        host_row["avg_read_identity"] if host_row else ""
                    ),
                    "host_filtered_consensus_ref_identity": (
                        host_row["consensus_ref_identity"] if host_row else ""
                    ),
                    "comparison_status": comparison_status,
                }
            )

    normalized.sort(key=lambda row: (row["run_accession"], row["pass"], row["Assembly"]))
    comparison.sort(key=lambda row: (row["run_accession"], row["Assembly"]))
    _write_tsv(summary_path, SUMMARY_FIELDS, normalized)
    _write_tsv(comparison_path, COMPARISON_FIELDS, comparison)
    return EsvirituSummary(
        pass_tables=len(expected_runs) * len(PASSES),
        summary_rows=len(normalized),
        candidate_rows=len(comparison),
    )
