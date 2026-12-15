from pathlib import Path

import pytest

from densovirus_sra.metadata import (
    enrich_with_biosamples,
    fetch_biosamples,
    parse_biosample_xml,
    parse_runinfo_csv,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def fixture(name: str) -> str:
    return (PROJECT_ROOT / "tests" / "fixtures" / name).read_text()


def test_parse_runinfo_normalizes_required_fields_and_preserves_missing_runs() -> None:
    rows = parse_runinfo_csv(
        fixture("runinfo.csv"), ["SRR000002", "SRR000001", "SRR000003"]
    )

    assert [row.run_accession for row in rows] == [
        "SRR000001",
        "SRR000002",
        "SRR000003",
    ]
    first = rows[0]
    assert first.biosample == "SAMN1"
    assert first.bioproject == "PRJNA1"
    assert first.submission == "SRA123"
    assert first.submitter == "Example Center"
    assert first.organism == "Homo sapiens"
    assert first.sample_name == "sample one"
    assert first.platform == "ILLUMINA"
    assert first.layout == "PE"
    assert first.spots == 1_000
    assert first.bases == 300_000
    assert first.reported_bytes == 1_500_000
    assert rows[1].layout == "SE"
    assert rows[2].metadata_status == "missing_runinfo"
    assert rows[2].run_accession == "SRR000003"


def test_parse_runinfo_rejects_duplicate_returned_runs() -> None:
    text = fixture("runinfo.csv")
    duplicate = text + text.splitlines()[1] + "\n"

    with pytest.raises(ValueError, match="duplicate RunInfo"):
        parse_runinfo_csv(duplicate, ["SRR000001", "SRR000002"])


def test_biosample_attributes_enrich_source_and_flag_missing_attributes() -> None:
    run_rows = parse_runinfo_csv(
        fixture("runinfo.csv"), ["SRR000001", "SRR000002"]
    )
    biosamples = parse_biosample_xml(fixture("biosample.xml"))

    enriched = enrich_with_biosamples(run_rows, biosamples)

    assert enriched[0].source_name == "blood plasma"
    assert enriched[0].sample_name == "donor one"
    assert enriched[0].submitter == "Example Center"
    assert enriched[0].biosample_status == "ok"
    assert enriched[1].source_name == ""
    assert enriched[1].sample_name == "sample two"
    assert enriched[1].biosample_status == "missing_attributes"


def test_missing_biosample_record_is_explicitly_flagged() -> None:
    run_rows = parse_runinfo_csv(fixture("runinfo.csv"), ["SRR000001"])

    enriched = enrich_with_biosamples(run_rows, {})

    assert enriched[0].biosample_status == "missing_biosample"
    assert enriched[0].source_name == ""


def test_fetch_biosamples_resolves_insdc_accessions_to_uids_before_efetch(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    calls: list[str] = []

    def fake_download(url: str, attempts: int = 4) -> str:
        calls.append(url)
        if "esearch.fcgi" in url:
            assert "SAMEA8534496" in url
            return '{"esearchresult":{"idlist":["18667212"]}}'
        assert "efetch.fcgi" in url
        assert "id=18667212" in url
        return (
            '<BioSampleSet><BioSample accession="SAMEA8534496">'
            "<Attributes><Attribute attribute_name=\"source name\">spider</Attribute>"
            "</Attributes></BioSample></BioSampleSet>"
        )

    monkeypatch.setattr("densovirus_sra.metadata._download", fake_download)

    result = fetch_biosamples(["SAMEA8534496"], tmp_path)

    assert result["SAMEA8534496"].source_name == "spider"
    assert len(calls) == 2
