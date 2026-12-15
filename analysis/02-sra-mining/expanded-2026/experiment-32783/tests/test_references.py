import csv
from pathlib import Path

import pytest

from densovirus_sra.references import normalize_records, write_reference_bundle


PROJECT_ROOT = Path(__file__).resolve().parents[1]
REQUESTED = (
    "NC_076998",
    "PQ335166",
    "OQ835745.1",
    "MN968058",
    "MN687954.1",
)


def fixture_text() -> str:
    return (PROJECT_ROOT / "tests" / "fixtures" / "nuccore_records.fasta").read_text()


def test_normalize_records_resolves_versions_and_preserves_requested_order() -> None:
    records = normalize_records(fixture_text(), REQUESTED)

    assert [record.accession_version for record in records] == [
        "NC_076998.1",
        "PQ335166.1",
        "OQ835745.1",
        "MN968058.1",
        "MN687954.1",
    ]
    assert records[0].sequence == "ACGTACGT"


@pytest.mark.parametrize(
    "response,match",
    [
        (">NC_076998.1 a\nACGT\n>NC_076998.1 duplicate\nACGT\n", "duplicate"),
        (">NC_076998.1 only\nACGT\n", "missing"),
        (
            fixture_text() + ">AY123456.1 unexpected\nACGT\n",
            "unexpected",
        ),
    ],
)
def test_normalize_records_rejects_duplicate_missing_or_unexpected_records(
    response: str, match: str
) -> None:
    with pytest.raises(ValueError, match=match):
        normalize_records(response, REQUESTED)


def test_write_reference_bundle_normalizes_headers_and_records_literal_checksums(
    tmp_path: Path,
) -> None:
    records = normalize_records(fixture_text(), REQUESTED)
    fasta = tmp_path / "densovirus.fasta"
    provenance = tmp_path / "references.tsv"

    write_reference_bundle(records, fasta, provenance)

    assert fasta.read_text() == (
        ">NC_076998.1\nACGTACGT\n"
        ">PQ335166.1\nAAAACCCC\n"
        ">OQ835745.1\nGGGGTTTT\n"
        ">MN968058.1\nACACACAC\n"
        ">MN687954.1\nTGTGTGTG\n"
    )
    rows = list(csv.DictReader(provenance.open(newline=""), delimiter="\t"))
    assert [(row["accession_version"], row["length"], row["sha256"]) for row in rows] == [
        (
            "NC_076998.1",
            "8",
            "b28b7e7e6b70661dfee15d5290c4bca097ca145f721c4fbc4de73ad1d1660b8b",
        ),
        (
            "PQ335166.1",
            "8",
            "a6c7cf707ec32204560c3967f3af57cb57cd3faa8302c0a1a6f36a5d78abfa2e",
        ),
        (
            "OQ835745.1",
            "8",
            "2e2a29ca886851ecb1589daf3e29a724fab24e23c7cd109363a9437d1d729c69",
        ),
        (
            "MN968058.1",
            "8",
            "9110442a5cc980d63ab57747020f39cdadaea1e27563449f672d25aa8df36a78",
        ),
        (
            "MN687954.1",
            "8",
            "fc7d0c7835a5f360b23b0ee750badb383dc32146173b4a757e105a302a2e3fef",
        ),
    ]
