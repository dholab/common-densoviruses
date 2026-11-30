"""Build the expanded legacy-compatible densovirus SRA report."""

from __future__ import annotations

import csv
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Mapping, Sequence

from .reconcile import Reconciliation, ReconciliationRow


@dataclass(frozen=True)
class ReportRow:
    biosample: str
    mapped_reads: str
    sra_accession: str
    bioproject: str
    submission: str
    organism: str
    sra_sample_name: str
    source_name: str
    submission_accession: str
    submitter: str
    release_date: str
    platform: str
    instrument: str
    layout: str
    expected_bytes: str
    spots: str
    bases: str
    average_bases_per_read: str
    library_strategy: str
    library_source: str
    library_selection: str
    library_name: str
    logan_references: str
    logan_qualifying_alignment_count: str
    logan_best_mapq: str
    logan_max_aligned_bases: str
    mapping_status: str
    result_flag: str
    distinct_mapped_templates: str
    alignment_records: str
    primary_alignments: str
    secondary_alignments: str
    supplementary_alignments: str
    multi_reference_templates: str
    templates_by_reference: str
    bam_path: str
    bam_sha256: str
    minimap2_preset: str
    preset_flag: str
    resource_flag: str
    metadata_status: str
    biosample_status: str


REPORT_FIELDS = tuple(ReportRow.__dataclass_fields__)
MAPPING_METRIC_FIELDS = (
    "distinct_mapped_templates",
    "alignment_records",
    "primary_alignments",
    "secondary_alignments",
    "supplementary_alignments",
    "multi_reference_templates",
)


def _submission(row: Mapping[str, str]) -> str:
    submitter = row.get("submitter", "")
    date = row.get("release_date", "")[:10]
    return ", ".join(value for value in (submitter, date) if value)


def _mapping_values(result: ReconciliationRow) -> dict[str, str]:
    if result.category in {"complete", "zero_hit"}:
        return {
            field: str(getattr(result, field))
            for field in MAPPING_METRIC_FIELDS
        }
    return {field: "pending" if result.category == "pending" else "unavailable" for field in MAPPING_METRIC_FIELDS}


def build_report(
    manifest_rows: Sequence[Mapping[str, str]], reconciliation: Reconciliation
) -> list[ReportRow]:
    """Join metadata, Logan evidence, and reconciled mapping outcomes."""

    outcomes = {row.run_accession: row for row in reconciliation.rows}
    if len(outcomes) != len(reconciliation.rows):
        raise ValueError("duplicate reconciliation accessions")
    report: list[ReportRow] = []
    for source in manifest_rows:
        run = source["run_accession"]
        outcome = outcomes.get(
            run, ReconciliationRow(run, "pending", "missing_reconciliation")
        )
        metrics = _mapping_values(outcome)
        report.append(
            ReportRow(
                biosample=source.get("biosample", ""),
                mapped_reads=metrics["distinct_mapped_templates"],
                sra_accession=run,
                bioproject=source.get("bioproject", ""),
                submission=_submission(source),
                organism=source.get("organism", ""),
                sra_sample_name=source.get("sample_name", ""),
                source_name=source.get("source_name", ""),
                submission_accession=source.get("submission", ""),
                submitter=source.get("submitter", ""),
                release_date=source.get("release_date", ""),
                platform=source.get("platform", ""),
                instrument=source.get("instrument", ""),
                layout=source.get("layout", ""),
                expected_bytes=source.get("expected_bytes", ""),
                spots=source.get("spots", ""),
                bases=source.get("bases", ""),
                average_bases_per_read=source.get("average_bases_per_read", ""),
                library_strategy=source.get("library_strategy", ""),
                library_source=source.get("library_source", ""),
                library_selection=source.get("library_selection", ""),
                library_name=source.get("library_name", ""),
                logan_references=source.get("references", ""),
                logan_qualifying_alignment_count=source.get(
                    "qualifying_alignment_count", ""
                ),
                logan_best_mapq=source.get("best_mapq", ""),
                logan_max_aligned_bases=source.get("max_aligned_bases", ""),
                mapping_status=outcome.category,
                result_flag=outcome.reason,
                distinct_mapped_templates=metrics["distinct_mapped_templates"],
                alignment_records=metrics["alignment_records"],
                primary_alignments=metrics["primary_alignments"],
                secondary_alignments=metrics["secondary_alignments"],
                supplementary_alignments=metrics["supplementary_alignments"],
                multi_reference_templates=metrics["multi_reference_templates"],
                templates_by_reference=outcome.templates_by_reference,
                bam_path=outcome.bam_path,
                bam_sha256=outcome.bam_sha256,
                minimap2_preset=source.get("preset", ""),
                preset_flag=source.get("preset_flag", ""),
                resource_flag=source.get("resource_flag", ""),
                metadata_status=source.get("metadata_status", ""),
                biosample_status=source.get("biosample_status", ""),
            )
        )

    if any(row.mapping_status in {"complete", "zero_hit"} for row in report):
        report.sort(
            key=lambda row: (
                0 if row.distinct_mapped_templates.isdigit() else 1,
                -int(row.distinct_mapped_templates)
                if row.distinct_mapped_templates.isdigit()
                else 0,
                row.sra_accession,
            )
        )
    else:
        report.sort(
            key=lambda row: (-int(row.logan_max_aligned_bases or 0), row.sra_accession)
        )
    return report


def write_report_tsv(rows: Sequence[ReportRow], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=REPORT_FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)


def write_report_markdown(rows: Sequence[ReportRow], path: Path, tsv_name: str) -> None:
    counts: dict[str, int] = {}
    for row in rows:
        counts[row.mapping_status] = counts.get(row.mapping_status, 0) + 1
    summary = ", ".join(f"{key}: {counts[key]:,}" for key in sorted(counts))
    lines = [
        "# Expanded densovirus SRA metadata",
        "",
        f"This report contains **{len(rows):,}** Logan-selected SRA runs ({summary}).",
        "",
        f"The canonical complete table is [`{tsv_name}`]({tsv_name}). It preserves the legacy BioSample, mapped reads, SRA accession, BioProject, submission, organism, SRA sample name, and source name fields and adds NCBI, Logan, remapping, and artifact provenance fields.",
        "",
        "For compatibility, the legacy `mapped_reads` field is the number of distinct mapped read templates after remapping; paired `/1` and `/2` records count once.",
        "",
        "Before execute-node mapping, remapping metrics are explicitly labeled `pending`; they are not zero-hit calls.",
        "",
        "## Highest-priority preview",
        "",
        "| SRA accession | BioSample | Organism | Logan references | Logan max aligned bp | Mapping status | Mapped templates |",
        "|---|---|---|---|---:|---|---:|",
    ]
    for row in rows[:25]:
        values = (
            row.sra_accession,
            row.biosample,
            row.organism,
            row.logan_references,
            row.logan_max_aligned_bases,
            row.mapping_status,
            row.distinct_mapped_templates,
        )
        lines.append("| " + " | ".join(value.replace("|", "\\|") for value in values) + " |")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
