import csv
from pathlib import Path

from densovirus_sra.reconcile import Reconciliation, ReconciliationRow
from densovirus_sra.report import REPORT_FIELDS, build_report


EXPERIMENT = Path(__file__).resolve().parents[1]


def manifest_row(run: str, aligned: str = "250") -> dict[str, str]:
    return {
        "run_accession": run,
        "biosample": "SAMN1",
        "bioproject": "PRJNA1",
        "submission": "SRA1",
        "submitter": "Example Lab",
        "release_date": "2024-01-02 00:00:00",
        "organism": "Homo sapiens",
        "sample_name": "sample one",
        "source_name": "plasma",
        "platform": "ILLUMINA",
        "instrument": "NovaSeq",
        "layout": "PE",
        "expected_bytes": "1000",
        "spots": "10",
        "bases": "100",
        "average_bases_per_read": "5",
        "library_strategy": "WGS",
        "library_source": "GENOMIC",
        "library_selection": "RANDOM",
        "library_name": "lib",
        "references": "densovirus.NC_076998.1",
        "qualifying_alignment_count": "2",
        "best_mapq": "60",
        "max_aligned_bases": aligned,
        "preset": "sr",
        "preset_flag": "",
        "resource_flag": "",
        "metadata_status": "ok",
        "biosample_status": "ok",
    }


def reconciliation(rows: list[ReconciliationRow]) -> Reconciliation:
    return Reconciliation(tuple(rows))


def test_report_preserves_legacy_fields_and_labels_pending_metrics() -> None:
    pending = ReconciliationRow("SRR000001", "pending", "not_submitted")
    complete = ReconciliationRow(
        "SRR000002",
        "complete",
        "validated",
        bam_path="/staging/SRR000002.mapped.bam",
        bam_sha256="a" * 64,
        distinct_mapped_templates=3,
        alignment_records=7,
        primary_alignments=3,
        secondary_alignments=2,
        supplementary_alignments=2,
        multi_reference_templates=1,
        templates_by_reference="ref_a:3;ref_b:1",
    )

    rows = build_report(
        [manifest_row("SRR000001", "500"), manifest_row("SRR000002", "250")],
        reconciliation([pending, complete]),
    )

    assert set(
        (
            "biosample",
            "mapped_reads",
            "sra_accession",
            "bioproject",
            "submission",
            "organism",
            "sra_sample_name",
            "source_name",
        )
    ).issubset(REPORT_FIELDS)
    assert rows[0].sra_accession == "SRR000002"
    assert rows[0].mapped_reads == "3"
    assert rows[0].secondary_alignments == "2"
    assert rows[0].supplementary_alignments == "2"
    assert rows[0].templates_by_reference == "ref_a:3;ref_b:1"
    assert rows[1].mapped_reads == "pending"
    assert rows[1].alignment_records == "pending"
    assert rows[1].submission == "Example Lab, 2024-01-02"
    assert rows[1].submission_accession == "SRA1"


def test_actual_manifest_keeps_all_1151_rows_before_submission() -> None:
    with (EXPERIMENT / "manifests" / "sra-runs.tsv").open(newline="") as handle:
        manifest = list(csv.DictReader(handle, delimiter="\t"))
    pending = reconciliation(
        [
            ReconciliationRow(row["run_accession"], "pending", "not_submitted")
            for row in manifest
        ]
    )
    rows = build_report(manifest, pending)
    assert len(rows) == 1151
    assert all(row.mapped_reads == "pending" for row in rows)
    assert rows == sorted(rows, key=lambda row: (-int(row.logan_max_aligned_bases), row.sra_accession))
