from types import SimpleNamespace

from densovirus_sra.reconcile import (
    Reconciliation,
    ReconciliationRow,
    RunArtifacts,
    read_reconciliation,
    reconcile,
    write_reconciliation,
)


REFERENCE_SHA = "r" * 64
BAM_SHA = "b" * 64


def artifact(
    run: str,
    *,
    status: str = "success",
    reference_sha256: str = REFERENCE_SHA,
    bam_sha256: str = BAM_SHA,
    checksum_sha256: str = BAM_SHA,
    bam_exists: bool = True,
    index_exists: bool = True,
    metrics_exists: bool = True,
    partial_exists: bool = False,
    templates: int = 2,
) -> RunArtifacts:
    return RunArtifacts(
        run_accession=run,
        status=status,
        reference_sha256=reference_sha256,
        bam_sha256=bam_sha256,
        checksum_sha256=checksum_sha256,
        checksum_filename=f"{run}.mapped.bam",
        bam_exists=bam_exists,
        index_exists=index_exists,
        metrics_exists=metrics_exists,
        partial_exists=partial_exists,
        bam_path=f"/staging/{run}.mapped.bam",
        metrics={
            "distinct_mapped_templates": str(templates),
            "alignment_records": str(templates * 2),
            "primary_alignments": str(templates),
            "secondary_alignments": str(templates),
            "supplementary_alignments": "0",
            "multi_reference_templates": str(templates),
            "templates_by_reference": f"ref_a:{templates};ref_b:{templates}",
        },
    )


def test_reconcile_assigns_every_run_to_exactly_one_category() -> None:
    runs = [
        "SRR000001",
        "SRR000002",
        "SRR000003",
        "SRR000004",
        "SRR000005",
        "SRR000006",
        "SRR000007",
        "SRR000008",
        "SRR000009",
    ]
    expected = [SimpleNamespace(run_accession=run) for run in runs]
    artifacts = [
        artifact(runs[0]),
        artifact(runs[1], templates=0),
        artifact(runs[3], status="failed", bam_exists=False, index_exists=False, metrics_exists=False),
        artifact(runs[4], reference_sha256="stale"),
        artifact(runs[5], checksum_sha256="c" * 64),
        artifact(runs[6], index_exists=False),
        artifact(runs[7], status="", bam_exists=False, index_exists=False, metrics_exists=False, partial_exists=True),
        artifact(runs[8]),
        artifact(runs[8]),
    ]

    result = reconcile(expected, artifacts, REFERENCE_SHA)

    assert len(result.rows) == len(runs)
    assert {row.run_accession for row in result.rows} == set(runs)
    assert result.by_category == {
        "complete": (runs[0],),
        "zero_hit": (runs[1],),
        "missing": (runs[2],),
        "failed": (runs[3],),
        "stale": (runs[4],),
        "invalid": (runs[5], runs[6], runs[7], runs[8]),
    }
    reasons = {row.run_accession: row.reason for row in result.rows}
    assert reasons[runs[5]] == "bam_checksum_mismatch"
    assert reasons[runs[6]] == "missing_index"
    assert reasons[runs[7]] == "partial_artifact"
    assert reasons[runs[8]] == "duplicate_status"


def test_missing_can_be_explicitly_reported_as_pending() -> None:
    expected = [SimpleNamespace(run_accession="ERR000001")]
    result = reconcile(expected, [], REFERENCE_SHA, allow_pending=True)
    assert result.rows[0].category == "pending"


def test_reconciliation_tsv_has_no_trailing_whitespace_and_round_trips(tmp_path) -> None:
    result = Reconciliation(
        (
            ReconciliationRow("ERR000001", "pending", "not_submitted"),
            ReconciliationRow(
                "ERR000002",
                "zero_hit",
                "validated",
                templates_by_reference="",
            ),
        )
    )
    path = tmp_path / "reconciliation.tsv"

    write_reconciliation(result, path)

    assert all(line == line.rstrip() for line in path.read_text().splitlines())
    assert read_reconciliation(path) == result
