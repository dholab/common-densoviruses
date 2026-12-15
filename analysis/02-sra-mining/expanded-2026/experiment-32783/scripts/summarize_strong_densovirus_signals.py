#!/usr/bin/env python3
"""Create comparable forensic summaries from the retained mapped-read BAMs."""

from __future__ import annotations

import argparse
import csv
import math
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import Iterable

from densovirus_sra.authenticity import read_fasta
from densovirus_sra.strong_signal import (
    AlignmentEvidence,
    breadth_by_reference,
    consensus_calls,
    consensus_distance,
    exact_fragment_overlap,
    group_templates,
    deduplicate_templates,
    molecule_breadth_by_reference,
    parse_sam_alignment,
    prevalence_intervals,
)


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--shared-project", action="append", default=[])
    parser.add_argument("--fragment-pair", action="append", default=[])
    parser.add_argument("--minimum-mapq", type=int, default=20)
    parser.add_argument("--minimum-base-quality", type=int, default=30)
    parser.add_argument("--consensus-minimum-depth", type=int, default=3)
    parser.add_argument("--consensus-minimum-fraction", type=float, default=0.8)
    return parser.parse_args()


def write_tsv(path: Path, fieldnames: list[str], rows: Iterable[dict[str, object]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def load_metadata(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    required = {"sra_accession", "bioproject", "bam_path"}
    if not rows or not required.issubset(rows[0]):
        raise ValueError(f"metadata must contain {', '.join(sorted(required))}")
    return sorted(rows, key=lambda row: row["sra_accession"])


def read_bam(
    samtools: str,
    bam_path: str,
    references: dict[str, str],
    minimum_mapq: int,
    minimum_base_quality: int,
) -> list[AlignmentEvidence]:
    command = [samtools, "view", "-h", bam_path]
    process = subprocess.Popen(command, stdout=subprocess.PIPE, text=True)
    assert process.stdout is not None
    records: list[AlignmentEvidence] = []
    try:
        for line in process.stdout:
            record = parse_sam_alignment(
                line,
                references,
                minimum_mapq=minimum_mapq,
                minimum_base_quality=minimum_base_quality,
            )
            if record is not None:
                records.append(record)
    finally:
        process.stdout.close()
    status = process.wait()
    if status:
        raise subprocess.CalledProcessError(status, command)
    return records


def interval_text(intervals: list[tuple[int, int]]) -> str:
    return ";".join(f"{start}-{end}" for start, end in intervals) or "NA"


def reference_calls(reference: str, sequence: str) -> dict[tuple[str, int], str]:
    return {(reference, position): base for position, base in enumerate(sequence, 1) if base in "ACGT"}


def main() -> None:
    args = arguments()
    if args.consensus_minimum_depth < 1 or not 0 < args.consensus_minimum_fraction <= 1:
        raise ValueError("consensus depth must be positive and fraction in (0, 1]")
    provenance = {
        "minimum_mapq": args.minimum_mapq,
        "minimum_base_quality": args.minimum_base_quality,
        "consensus_minimum_depth": args.consensus_minimum_depth,
        "consensus_minimum_fraction": args.consensus_minimum_fraction,
        "consensus_deduplicated": "true",
        "deduplication_method": "template_endpoints_orientation_v1",
        "representative_method": "sum_passing_baseq_desc;sum_mapq_desc;qname_asc;end_signatures_asc",
        "mate_overlap_method": "highest_passing_baseq_once;equal_quality_conflict_masked",
        "alignment_filter": "primary_mapped;exclude_flags_0x904;retain_duplicate_flagged_for_own_collapse",
    }

    def write_table(path: Path, fields: list[str], rows: Iterable[dict[str, object]],
                    *, status: str, unit: str) -> None:
        table_provenance = {**provenance, "deduplication_status": status, "depth_unit": unit}
        write_tsv(path, fields + list(table_provenance),
                  ({**row, **table_provenance} for row in rows))

    references = read_fasta(args.reference)
    metadata = load_metadata(args.metadata)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    shared_projects = set(args.shared_project)
    requested_pairs: set[tuple[str, str]] = set()
    for value in args.fragment_pair:
        parts = value.split(":")
        if len(parts) != 2 or not all(parts):
            raise ValueError(f"invalid --fragment-pair: {value}")
        requested_pairs.add(tuple(sorted(parts)))
    retained_runs = {run for pair in requested_pairs for run in pair}

    alignments: dict[str, list[AlignmentEvidence]] = {}
    consensus: dict[str, dict[tuple[str, int], str]] = {}
    project_positions: dict[tuple[str, str], dict[str, set[int]]] = defaultdict(dict)
    metric_rows: list[dict[str, object]] = []
    distance_rows: list[dict[str, object]] = []

    for row in metadata:
        run = row["sra_accession"]
        records = read_bam(
            args.samtools,
            row["bam_path"],
            references,
            args.minimum_mapq,
            args.minimum_base_quality,
        )
        templates = group_templates(records)
        molecules = deduplicate_templates(templates)
        molecule_summaries = molecule_breadth_by_reference(
            molecules, {name: len(sequence) for name, sequence in references.items()}
        )
        calls = consensus_calls(records, minimum_depth=args.consensus_minimum_depth,
                                minimum_fraction=args.consensus_minimum_fraction)
        consensus[run] = calls
        summaries = breadth_by_reference(records, {name: len(sequence) for name, sequence in references.items()})
        for reference in sorted(references):
            summary = summaries[reference]
            reference_templates = [template for template in templates if reference in template.references]
            reference_molecules = [template for template in molecules if reference in template.references]
            coordinate_molecules = len(reference_molecules)
            exact_template_molecules = len({template.fragment_signature for template in reference_templates})
            deduplicated = molecule_summaries[reference]
            metric_rows.append(
                {
                    "run_accession": run,
                    "biosample": row.get("biosample", ""),
                    "bioproject": row["bioproject"],
                    "organism": row.get("organism", ""),
                    "reference": reference,
                    "reference_length": summary.reference_length,
                    "metadata_distinct_mapped_templates": row.get("distinct_mapped_templates", ""),
                    "primary_alignments": summary.primary_alignments,
                    "filtered_templates": len(reference_templates),
                    "paired_filtered_templates": sum(len(t.records) == 2 for t in reference_templates),
                    "single_end_or_orphan_filtered_templates": sum(len(t.records) == 1 for t in reference_templates),
                    "coordinate_molecules": coordinate_molecules,
                    "coordinate_duplicate_fraction": (
                        f"{1 - coordinate_molecules / len(reference_templates):.8g}"
                        if reference_templates else "NA"
                    ),
                    "exact_template_molecules": exact_template_molecules,
                    "dedup_breadth_1x_bases": deduplicated.covered_bases[1],
                    "dedup_breadth_3x_bases": deduplicated.covered_bases[3],
                    "dedup_breadth_10x_bases": deduplicated.covered_bases[10],
                    "dedup_mean_depth": f"{deduplicated.mean_depth:.8g}",
                    "breadth_1x_bases": summary.covered_bases[1],
                    "breadth_3x_bases": summary.covered_bases[3],
                    "breadth_10x_bases": summary.covered_bases[10],
                    "breadth_1x_fraction": f"{summary.covered_bases[1] / summary.reference_length:.8g}",
                    "mean_depth": f"{summary.mean_depth:.8g}",
                    "median_nonzero_depth": f"{summary.median_nonzero_depth:.8g}",
                    "maximum_depth": summary.maximum_depth,
                }
            )
            distance = consensus_distance(calls, reference_calls(reference, references[reference]))
            distance_rows.append(
                {
                    "comparison": "reference",
                    "sample_a": run,
                    "sample_b": reference,
                    "reference": reference,
                    "callable_positions": distance.callable_positions,
                    "differences": distance.differences,
                    "identity": "NA" if distance.identity is None else f"{distance.identity:.8g}",
                }
            )
        if row["bioproject"] in shared_projects:
            for reference in references:
                project_positions[(row["bioproject"], reference)][run] = {
                    position
                    for record in records
                    if record.reference == reference
                    for position in record.covered_positions
                }
        if run in retained_runs:
            alignments[run] = records

    metric_fields = [
        "run_accession", "biosample", "bioproject", "organism", "reference",
        "reference_length", "metadata_distinct_mapped_templates", "primary_alignments",
        "filtered_templates", "paired_filtered_templates", "single_end_or_orphan_filtered_templates",
        "coordinate_molecules", "coordinate_duplicate_fraction", "exact_template_molecules",
        "dedup_breadth_1x_bases", "dedup_breadth_3x_bases", "dedup_breadth_10x_bases",
        "dedup_mean_depth",
        "breadth_1x_bases", "breadth_3x_bases",
        "breadth_10x_bases", "breadth_1x_fraction", "mean_depth",
        "median_nonzero_depth", "maximum_depth",
    ]
    write_table(args.output_dir / "existing-bam-metrics.tsv", metric_fields, metric_rows,
                status="raw_and_template_deduplicated", unit="raw_alignment_and_deduplicated_template")

    shared_rows: list[dict[str, object]] = []
    for (project, reference), positions_by_run in sorted(project_positions.items()):
        run_count = len(positions_by_run)
        thresholds = sorted({1, run_count, *(max(1, math.ceil(run_count * fraction)) for fraction in (0.1, 0.25, 0.5, 0.75, 0.9))})
        for minimum_runs in thresholds:
            intervals = prevalence_intervals(positions_by_run, minimum_runs=minimum_runs)
            shared_rows.append(
                {
                    "bioproject": project,
                    "reference": reference,
                    "total_runs": run_count,
                    "minimum_runs": minimum_runs,
                    "minimum_fraction": f"{minimum_runs / run_count:.8g}",
                    "covered_bases": sum(end - start + 1 for start, end in intervals),
                    "intervals": interval_text(intervals),
                }
            )
    write_table(
        args.output_dir / "shared-coverage.tsv",
        ["bioproject", "reference", "total_runs", "minimum_runs", "minimum_fraction", "covered_bases", "intervals"],
        shared_rows, status="raw_covered_coordinate_union", unit="alignment_coverage_presence",
    )

    overlap_rows: list[dict[str, object]] = []
    for sample_a, sample_b in sorted(requested_pairs):
        if sample_a not in alignments or sample_b not in alignments:
            raise ValueError(f"requested pair absent from metadata: {sample_a}:{sample_b}")
        for reference in sorted(references):
            a_records = [record for record in alignments[sample_a] if record.reference == reference]
            b_records = [record for record in alignments[sample_b] if record.reference == reference]
            overlap = exact_fragment_overlap(a_records, b_records)
            overlap_rows.append(
                {
                    "sample_a": sample_a,
                    "sample_b": sample_b,
                    "reference": reference,
                    "shared_fragments": overlap.shared,
                    "sample_a_fragments": overlap.sample_a,
                    "sample_b_fragments": overlap.sample_b,
                    "fraction_of_a_shared": f"{overlap.shared / overlap.sample_a:.8g}" if overlap.sample_a else "NA",
                    "fraction_of_b_shared": f"{overlap.shared / overlap.sample_b:.8g}" if overlap.sample_b else "NA",
                }
            )
            a_calls = {key: value for key, value in consensus[sample_a].items() if key[0] == reference}
            b_calls = {key: value for key, value in consensus[sample_b].items() if key[0] == reference}
            distance = consensus_distance(a_calls, b_calls)
            distance_rows.append(
                {
                    "comparison": "sample_pair",
                    "sample_a": sample_a,
                    "sample_b": sample_b,
                    "reference": reference,
                    "callable_positions": distance.callable_positions,
                    "differences": distance.differences,
                    "identity": "NA" if distance.identity is None else f"{distance.identity:.8g}",
                }
            )
    write_table(
        args.output_dir / "exact-fragment-sharing.tsv",
        ["sample_a", "sample_b", "reference", "shared_fragments", "sample_a_fragments", "sample_b_fragments", "fraction_of_a_shared", "fraction_of_b_shared"],
        overlap_rows, status="unique_exact_alignment_end_signatures", unit="unique_alignment_end_fragment",
    )
    write_table(
        args.output_dir / "consensus-divergence.tsv",
        ["comparison", "sample_a", "sample_b", "reference", "callable_positions", "differences", "identity"],
        distance_rows, status="template_deduplicated", unit="deduplicated_template",
    )


if __name__ == "__main__":
    main()
