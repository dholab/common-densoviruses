from __future__ import annotations

import csv
from pathlib import Path

import pytest

from densovirus_sra.esviritu_summary import summarize_esviritu_results


HEADER = [
    "sample_ID",
    "filtered_reads_in_sample",
    "Name",
    "Length",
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
]


def write_info(
    root: Path,
    run: str,
    pass_name: str,
    rows: list[dict[str, str]],
) -> None:
    directory = root / run / pass_name
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{run}_{pass_name}.detected_virus.info.tsv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=HEADER, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def candidate(run: str, pass_name: str, *, reads: int, covered: int) -> dict[str, str]:
    return {
        "sample_ID": f"{run}_{pass_name}",
        "filtered_reads_in_sample": "1000",
        "Name": "Example virus",
        "Length": "100",
        "Accession": "NC_1.1",
        "Assembly": "GCF_1",
        "Asm_length": "100",
        "family": "f__Exampleviridae",
        "genus": "g__Examplevirus",
        "species": "s__Example virus",
        "subspecies": "t__Example virus",
        "read_count": str(reads),
        "covered_bases": str(covered),
        "mean_coverage": "2.5",
        "avg_read_identity": "0.98",
        "consensus_ref_identity": "0.99",
        "RPKMF": "1.25",
    }


def test_summary_preserves_all_pass_rows_and_compares_host_retention(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    for run in ("ERR1", "ERR2"):
        write_info(raw, run, "sensitivity", [candidate(run, "sensitivity", reads=10, covered=80)])
        write_info(raw, run, "host_filtered", [candidate(run, "host_filtered", reads=8, covered=75)])

    summary_path = tmp_path / "four-pass-summary.tsv"
    comparison_path = tmp_path / "candidate-validation.tsv"
    result = summarize_esviritu_results(
        raw,
        summary_path,
        comparison_path,
        expected_runs=("ERR1", "ERR2"),
    )

    assert result.pass_tables == 4
    assert result.summary_rows == 4
    assert result.candidate_rows == 2
    summary = list(csv.DictReader(summary_path.open(), delimiter="\t"))
    assert {(row["run_accession"], row["pass"]) for row in summary} == {
        ("ERR1", "sensitivity"),
        ("ERR1", "host_filtered"),
        ("ERR2", "sensitivity"),
        ("ERR2", "host_filtered"),
    }
    sensitivity_row = next(
        row for row in summary if row["run_accession"] == "ERR1" and row["pass"] == "sensitivity"
    )
    assert sensitivity_row["breadth_percent"] == "80.000000"

    comparison = list(csv.DictReader(comparison_path.open(), delimiter="\t"))
    assert comparison[0]["sensitivity_read_count"] == "10"
    assert comparison[0]["host_filtered_read_count"] == "8"
    assert comparison[0]["read_retention_fraction"] == "0.800000"
    assert comparison[0]["comparison_status"] == "retained"
    assert comparison[0]["host_filtered_breadth_percent"] == "75.000000"


def test_summary_marks_candidate_absent_after_host_filter(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    write_info(raw, "ERR1", "sensitivity", [candidate("ERR1", "sensitivity", reads=3, covered=70)])
    write_info(raw, "ERR1", "host_filtered", [])

    summarize_esviritu_results(
        raw,
        tmp_path / "summary.tsv",
        tmp_path / "comparison.tsv",
        expected_runs=("ERR1",),
    )

    comparison = list(csv.DictReader((tmp_path / "comparison.tsv").open(), delimiter="\t"))
    assert comparison[0]["host_filtered_read_count"] == "0"
    assert comparison[0]["read_retention_fraction"] == "0.000000"
    assert comparison[0]["comparison_status"] == "removed"


def test_summary_marks_host_only_candidate_without_inventing_retention(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    write_info(raw, "ERR1", "sensitivity", [])
    write_info(raw, "ERR1", "host_filtered", [candidate("ERR1", "host_filtered", reads=2, covered=40)])

    summarize_esviritu_results(
        raw,
        tmp_path / "summary.tsv",
        tmp_path / "comparison.tsv",
        expected_runs=("ERR1",),
    )

    comparison = list(csv.DictReader((tmp_path / "comparison.tsv").open(), delimiter="\t"))
    assert comparison[0]["sensitivity_read_count"] == "0"
    assert comparison[0]["host_filtered_read_count"] == "2"
    assert comparison[0]["read_retention_fraction"] == ""
    assert comparison[0]["comparison_status"] == "host_only"


def test_summary_rejects_impossible_breadth(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    invalid = candidate("ERR1", "sensitivity", reads=3, covered=101)
    write_info(raw, "ERR1", "sensitivity", [invalid])
    write_info(raw, "ERR1", "host_filtered", [])

    with pytest.raises(ValueError, match="covered_bases"):
        summarize_esviritu_results(
            raw,
            tmp_path / "summary.tsv",
            tmp_path / "comparison.tsv",
            expected_runs=("ERR1",),
        )


def test_summary_rejects_cross_pass_metadata_drift(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    sensitive = candidate("ERR1", "sensitivity", reads=3, covered=70)
    host = candidate("ERR1", "host_filtered", reads=2, covered=60)
    host["Accession"] = "NC_CHANGED.1"
    write_info(raw, "ERR1", "sensitivity", [sensitive])
    write_info(raw, "ERR1", "host_filtered", [host])

    with pytest.raises(ValueError, match="metadata changed"):
        summarize_esviritu_results(
            raw,
            tmp_path / "summary.tsv",
            tmp_path / "comparison.tsv",
            expected_runs=("ERR1",),
        )


def test_summary_rejects_missing_pass_table(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    write_info(raw, "ERR1", "sensitivity", [])

    with pytest.raises(FileNotFoundError, match="host_filtered"):
        summarize_esviritu_results(
            raw,
            tmp_path / "summary.tsv",
            tmp_path / "comparison.tsv",
            expected_runs=("ERR1",),
        )


def test_committed_compact_results_reproduce_expected_headlines(tmp_path: Path) -> None:
    experiment_root = Path(__file__).resolve().parents[1]
    result = summarize_esviritu_results(
        experiment_root / "results" / "esviritu" / "raw",
        tmp_path / "summary.tsv",
        tmp_path / "comparison.tsv",
    )

    assert result.pass_tables == 4
    assert result.summary_rows == 21
    assert result.candidate_rows == 11
    rows = list(csv.DictReader((tmp_path / "comparison.tsv").open(), delimiter="\t"))
    headlines = {
        (row["run_accession"], row["Assembly"]): row
        for row in rows
        if row["Assembly"] == "GCF_029883595.1"
    }
    assert headlines[("ERR13760299", "GCF_029883595.1")]["host_filtered_read_count"] == "37786"
    assert headlines[("ERR13760299", "GCF_029883595.1")]["host_filtered_breadth_percent"] == "99.209064"
    assert headlines[("ERR13760302", "GCF_029883595.1")]["host_filtered_read_count"] == "306"
    assert headlines[("ERR13760302", "GCF_029883595.1")]["host_filtered_breadth_percent"] == "71.312527"
