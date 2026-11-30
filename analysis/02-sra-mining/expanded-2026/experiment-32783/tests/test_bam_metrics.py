from pathlib import Path

from densovirus_sra.bam_metrics import normalize_template_name, summarize_sam


FIXTURE = Path(__file__).parent / "fixtures" / "multimap.sam"


def test_normalize_template_name_only_removes_mate_suffixes() -> None:
    assert normalize_template_name("read/1") == "read"
    assert normalize_template_name("read/2") == "read"
    assert normalize_template_name("read/3") == "read/3"


def test_summarize_sam_preserves_record_classes_and_deduplicates_support() -> None:
    with FIXTURE.open() as handle:
        metrics = summarize_sam(handle)

    assert metrics.alignment_records == 5
    assert metrics.unmapped_records == 1
    assert metrics.primary_alignments == 3
    assert metrics.secondary_alignments == 1
    assert metrics.supplementary_alignments == 1
    assert metrics.distinct_mapped_templates == 2
    assert metrics.multi_reference_templates == 1
    assert metrics.templates_by_reference == {"ref_a": 2, "ref_b": 1}


def test_metrics_tsv_has_stable_reference_rows() -> None:
    with FIXTURE.open() as handle:
        rows = summarize_sam(handle).to_tsv_rows("TEST")

    assert rows[0][0] == "run_accession"
    assert rows[1][0] == "TEST"
    assert rows[1][-1] == "ref_a:2;ref_b:1"
