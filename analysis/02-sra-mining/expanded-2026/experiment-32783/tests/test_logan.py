import json
from pathlib import Path

import pytest

from densovirus_sra.logan import parse_cigar, parse_record, select_runs


PROJECT_ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize(
    ("cigar", "aligned", "query", "reference"),
    [
        ("200M", 200, 200, 200),
        ("100M1I100M", 200, 201, 200),
        ("100M5D100M", 200, 200, 205),
        ("50=10X140M", 200, 200, 200),
        ("10H20S200M30S5H", 200, 250, 200),
    ],
)
def test_parse_cigar_counts_only_alignment_operations_as_aligned_bases(
    cigar: str, aligned: int, query: int, reference: int
) -> None:
    lengths = parse_cigar(cigar)

    assert lengths.aligned_bases == aligned
    assert lengths.query_span == query
    assert lengths.reference_span == reference


@pytest.mark.parametrize("cigar", ["*", "", "100Mgarbage", "M100", "0M"])
def test_parse_cigar_rejects_missing_or_malformed_operations(cigar: str) -> None:
    with pytest.raises(ValueError):
        parse_cigar(cigar)


def test_parse_record_extracts_run_and_optional_integer_tags() -> None:
    record = parse_record(
        "SRR123456_789_ka:f:3.0\t16\tdensovirus.NC_076998.1\t9\t20\t"
        "25S200M5D10M\t*\t0\t0\tACGT\t*\tNM:i:7\tAS:i:181"
    )

    assert record.run_accession == "SRR123456"
    assert record.qname == "SRR123456_789_ka:f:3.0"
    assert record.flag == 16
    assert record.reference == "densovirus.NC_076998.1"
    assert record.position == 9
    assert record.mapq == 20
    assert record.lengths.aligned_bases == 210
    assert record.nm == 7
    assert record.as_score == 181


def test_select_runs_applies_inclusive_boundaries_and_unions_references() -> None:
    fixture = PROJECT_ROOT / "tests" / "fixtures" / "logan.sam"
    records = [
        parse_record(line)
        for line in fixture.read_text().splitlines()
        if line and not line.startswith("@")
    ]

    selected = select_runs(records, min_mapq=20, min_aligned_bases=200)

    assert set(selected) == {"SRR000001"}
    evidence = selected["SRR000001"]
    assert evidence.references == (
        "densovirus.NC_076998.1",
        "densovirus.PQ335166.1",
    )
    assert evidence.qualifying_alignment_count == 2
    assert evidence.best_mapq == 25
    assert evidence.max_aligned_bases == 250


def test_parse_record_rejects_non_sra_qname_and_missing_required_fields() -> None:
    with pytest.raises(ValueError, match="SRA run"):
        parse_record("not-a-run\t0\tref\t1\t20\t200M\t*\t0\t0\tA\t*")
    with pytest.raises(ValueError, match="11 SAM fields"):
        parse_record("SRR1\t0\tref")


def test_authoritative_summary_constants() -> None:
    summary = json.loads(
        (PROJECT_ROOT / "provenance" / "logan-input.json").read_text()
    )

    assert summary["record_count"] == 7_111
    assert summary["unique_run_count"] == 4_889
    assert summary["reference_count"] == 5
    assert summary["selected_run_count"] == 1_151
    assert set(summary["reference_counts"]) == {
        "densovirus.NC_076998.1",
        "densovirus.PQ335166.1",
        "densovirus.OQ835745.1",
        "densovirus.MN968058.1",
        "densovirus.MN687954.1",
    }
