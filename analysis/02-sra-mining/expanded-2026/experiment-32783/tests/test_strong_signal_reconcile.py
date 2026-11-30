import csv
import json
from pathlib import Path

import pytest

from densovirus_sra.strong_signal_reconcile import (
    ReconciliationError,
    interpret_run,
    reconcile,
    render_report,
    write_reconciliation,
)


FIELDS = [
    "run_accession", "biosample", "biosample_group", "bioproject", "material",
    "role", "selection_scope", "source_reference_circularity",
]


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def manifest_row(run: str, biosample: str, project: str, **overrides: str) -> dict[str, str]:
    row = dict.fromkeys(FIELDS, "")
    row.update(
        run_accession=run,
        biosample=biosample,
        biosample_group=biosample,
        bioproject=project,
        material="plasma",
        role="primary_human_candidate",
        selection_scope="sentinel",
        source_reference_circularity="not_known_reference_source",
    )
    row.update(overrides)
    return row


def make_result(root: Path, row: dict[str, str], *, focal=20, breadth=0.8, divergence=0.01) -> Path:
    directory = root / row["run_accession"]
    directory.mkdir()
    (directory / "status.json").write_text(json.dumps({"status": "success"}))
    (directory / "method.json").write_text(json.dumps({"scope": "bounded", "row": row}))
    (directory / "metrics.json").write_text(json.dumps({
        "total_input_templates": 1000,
        "mapped_templates": focal + 3,
        "viral_candidate_templates": focal,
        "deduplicated_viral_candidate_templates": focal - 2,
        "marker_template_counts": {"focal": focal, "densovirus_competitor": 2, "mammal_marker": 1},
    }))
    (directory / "contamination.json").write_text(json.dumps({"scope": "bounded marker evidence only"}))
    (directory / "assembly.json").write_text(json.dumps({"status": "assembled", "contig_count": 1}))
    write_tsv(directory / "coverage.tsv", [{
        "reference_id": "NC_076998.1", "length": "4678", "breadth_1x": str(breadth),
        "breadth_3x": str(breadth / 2), "breadth_10x": "0.1", "mean_depth": "4.2",
        "median_depth": "3", "callable_positions": "1000", "divergent_positions": "10",
        "divergence": str(divergence), "intervals_0based_halfopen": "[]",
    }])
    return directory


def accepting_validator(directory: Path, run: str):
    assert directory.name == run
    return {"status": json.loads((directory / "status.json").read_text())["status"]}


def test_missing_and_corrupt_transactions_fail_closed(tmp_path):
    rows = [manifest_row("SRR1", "SAM1", "PRJ1"), manifest_row("SRR2", "SAM2", "PRJ1")]
    manifest = tmp_path / "sentinel.tsv"; write_tsv(manifest, rows)
    results = tmp_path / "runs"; results.mkdir()
    make_result(results, rows[1])

    def validator(directory, run):
        raise ValueError("checksum mismatch")

    output = reconcile(manifest, None, results, validator=validator)
    assert [r["result_state"] for r in output.run_rows] == ["missing", "invalid"]
    assert output.run_rows[1]["validation_detail"] == "ValueError: checksum mismatch"
    assert output.run_rows[0]["viral_candidate_templates"] == ""


def test_technical_and_reaccessioned_runs_are_one_biological_unit(tmp_path):
    rows = [
        manifest_row("SRR1", "SAM1", "PRJ1", biosample_group="BIOLOGICAL-1"),
        manifest_row("ERR2", "SAM1-REACCESSION", "PRJ1", biosample_group="BIOLOGICAL-1"),
    ]
    manifest = tmp_path / "sentinel.tsv"; write_tsv(manifest, rows)
    results = tmp_path / "runs"; results.mkdir()
    for row in rows: make_result(results, row)
    output = reconcile(manifest, None, results, validator=accepting_validator)
    assert len(output.run_rows) == 2
    assert len(output.biosample_rows) == 1
    assert output.biosample_rows[0]["planned_run_count"] == 2
    assert output.biosample_rows[0]["validated_run_count"] == 2
    assert output.biosample_rows[0]["biological_unit_count"] == 1
    assert output.project_rows[0]["validated_biosample_count"] == 1
    assert output.run_rows[0]["negative_control_partners"] == ""


def test_project_denominator_is_complete_manifest_not_selected_subset(tmp_path):
    selected = [manifest_row("SRR1", "SAM1", "PRJ1")]
    complete = selected + [manifest_row("SRR2", "SAM2", "PRJ1"), manifest_row("SRR3", "SAM3", "PRJ1")]
    manifest = tmp_path / "sentinel.tsv"; write_tsv(manifest, selected)
    projects = tmp_path / "projects.tsv"; write_tsv(projects, complete)
    results = tmp_path / "runs"; results.mkdir(); make_result(results, selected[0])
    output = reconcile(manifest, projects, results, validator=accepting_validator)
    assert output.project_rows[0]["project_denominator_run_count"] == 3
    assert output.project_rows[0]["selected_run_count"] == 1
    assert output.project_rows[0]["denominator_status"] == "complete_manifest"


@pytest.mark.parametrize(
    "role,circularity,focal,breadth,expected",
    [
        ("negative_control", "not_known_reference_source", 12, 0.7, "negative_control_background"),
        ("source_reference_control", "reference_source:MN968058.1", 50, 1.0, "source_reference_control_not_independent"),
        ("reference_source_control", "reference_source_project:NC_076998.1", 50, 1.0, "source_reference_control_not_independent"),
        ("shared_region_control", "not_known_reference_source", 25, 0.2, "shared_region_pattern_requires_batch_explanation"),
        ("primary_human_candidate", "not_known_reference_source", 20, 0.8, "host_associated_sequence_candidate"),
        ("primary_human_candidate", "not_known_reference_source", 2, 0.02, "low_or_narrow_support_sequence_signal"),
        ("primary_human_candidate", "not_known_reference_source", 0, 0.0, "no_competitive_densovirus_signal"),
    ],
)
def test_interpretation_gates_are_control_and_support_aware(role, circularity, focal, breadth, expected):
    row = {
        "role": role,
        "source_reference_circularity": circularity,
        "result_state": "validated",
        "focal_templates": focal,
        "deduplicated_viral_candidate_templates": max(0, focal - 2),
        "best_breadth_1x": breadth,
        "best_breadth_3x": breadth / 2,
    }
    interpretation = interpret_run(row)
    assert interpretation["interpretation"] == expected
    assert "infection" in interpretation["claim_boundary"]


def test_manifest_duplicate_run_and_conflicting_biosample_fail_closed(tmp_path):
    rows = [manifest_row("SRR1", "SAM1", "PRJ1"), manifest_row("SRR1", "SAM2", "PRJ1")]
    manifest = tmp_path / "sentinel.tsv"; write_tsv(manifest, rows)
    results = tmp_path / "runs"; results.mkdir()
    with pytest.raises(ReconciliationError, match="duplicate run"):
        reconcile(manifest, None, results, validator=accepting_validator)


def test_embedded_transaction_identity_must_match_frozen_manifest(tmp_path):
    row = manifest_row("SRR1", "SAM1", "PRJ1")
    manifest = tmp_path / "sentinel.tsv"; write_tsv(manifest, [row])
    results = tmp_path / "runs"; results.mkdir(); directory = make_result(results, row)
    method = json.loads((directory / "method.json").read_text())
    method["row"]["biosample_group"] = "DIFFERENT"
    (directory / "method.json").write_text(json.dumps(method))
    output = reconcile(manifest, None, results, validator=accepting_validator)
    assert output.run_rows[0]["result_state"] == "invalid"
    assert "biosample_group" in output.run_rows[0]["validation_detail"]


def test_writers_emit_four_tables_and_provisional_report(tmp_path):
    row = manifest_row("SRR1", "SAM1", "PRJ1")
    manifest = tmp_path / "sentinel.tsv"; write_tsv(manifest, [row])
    results = tmp_path / "runs"; results.mkdir(); make_result(results, row)
    output = reconcile(manifest, None, results, validator=accepting_validator)
    tables = tmp_path / "tables"; write_reconciliation(tables, output)
    assert {path.name for path in tables.iterdir()} == {
        "run-summary.tsv", "biosample-summary.tsv", "project-summary.tsv", "candidate-interpretation.tsv"
    }
    report = render_report(output, expected_run_count=125)
    assert "1 of 125" in report
    assert "PROVISIONAL" in report
    assert "does not establish infection" in report


def test_blank_fragment_and_consensus_sharing_downgrades_candidate(tmp_path):
    blank = manifest_row("SRRBLANK", "SAM-B", "PRJ1", role="negative_control")
    sample = manifest_row("SRRSAMPLE", "SAM-S", "PRJ1", role="mammal_candidate")
    manifest = tmp_path / "sentinel.tsv"; write_tsv(manifest, [blank, sample])
    results = tmp_path / "runs"; results.mkdir()
    for row in (blank, sample): make_result(results, row)
    evidence = tmp_path / "evidence"; evidence.mkdir()
    write_tsv(evidence / "exact-fragment-sharing.tsv", [{
        "sample_a": "SRRBLANK", "sample_b": "SRRSAMPLE", "reference": "NC_076998.1",
        "shared_fragments": "11", "sample_a_fragments": "20", "sample_b_fragments": "100",
        "fraction_of_a_shared": "0.55", "fraction_of_b_shared": "0.11",
    }])
    write_tsv(evidence / "consensus-divergence.tsv", [{
        "comparison": "sample_pair", "sample_a": "SRRBLANK", "sample_b": "SRRSAMPLE",
        "reference": "NC_076998.1", "callable_positions": "900", "differences": "0", "identity": "1",
    }])
    write_tsv(evidence / "shared-coverage.tsv", [{
        "bioproject": "PRJ1", "reference": "NC_076998.1", "total_runs": "2", "minimum_runs": "2",
        "minimum_fraction": "1", "covered_bases": "700", "intervals": "100-800",
    }])
    output = reconcile(manifest, None, results, validator=accepting_validator, evidence_dir=evidence)
    by_run = {row["run_accession"]: row for row in output.run_rows}
    assert by_run["SRRSAMPLE"]["shared_fragments_with_negative_control"] == 11
    assert by_run["SRRSAMPLE"]["negative_control_consensus_identity"] == 1.0
    assert by_run["SRRSAMPLE"]["interpretation"] == "negative_control_linked_sequence_background"
    assert output.project_rows[0]["shared_coordinate_intervals"] == "100-800"


def test_zero_shared_fragments_do_not_downgrade_candidate(tmp_path):
    blank = manifest_row("SRRBLANK", "SAM-B", "PRJ1", role="negative_control")
    sample = manifest_row("SRRSAMPLE", "SAM-S", "PRJ1", role="mammal_candidate")
    manifest = tmp_path / "sentinel.tsv"; write_tsv(manifest, [blank, sample])
    results = tmp_path / "runs"; results.mkdir()
    for row in (blank, sample): make_result(results, row)
    evidence = tmp_path / "evidence"; evidence.mkdir()
    write_tsv(evidence / "exact-fragment-sharing.tsv", [{
        "sample_a": "SRRBLANK", "sample_b": "SRRSAMPLE", "reference": "NC_076998.1",
        "shared_fragments": "0", "sample_a_fragments": "20", "sample_b_fragments": "100",
        "fraction_of_a_shared": "0", "fraction_of_b_shared": "0",
    }])
    output = reconcile(manifest, None, results, validator=accepting_validator, evidence_dir=evidence)
    candidate = next(row for row in output.run_rows if row["run_accession"] == "SRRSAMPLE")
    assert candidate["interpretation"] == "host_associated_sequence_candidate"
