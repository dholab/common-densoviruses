from dataclasses import replace
from pathlib import Path

import pytest

from densovirus_sra.config import load_config
from densovirus_sra.manifest import (
    build_manifest,
    calculate_resources,
    choose_preset,
    select_smoke_runs,
)
from densovirus_sra.metadata import RunMetadata


PROJECT_ROOT = Path(__file__).resolve().parents[1]
GIB = 1024**3


@pytest.mark.parametrize(
    ("platform", "instrument", "library", "average", "preset", "flag"),
    [
        ("ILLUMINA", "NovaSeq", "WGS", 150.0, "sr", ""),
        ("BGISEQ", "BGISEQ-500", "WGS", 100.0, "sr", ""),
        ("DNBSEQ", "DNBSEQ-G400", "WGS", 100.0, "sr", ""),
        ("OXFORD_NANOPORE", "MinION", "WGS", 5000.0, "map-ont", ""),
        ("PACBIO_SMRT", "Sequel II", "HiFi CCS", 15000.0, "map-hifi", ""),
        ("PACBIO_SMRT", "RS II", "WGS", 10000.0, "map-pb", ""),
        ("UNKNOWN", "mystery", "", 300.0, "sr", "platform_fallback"),
        ("UNKNOWN", "mystery", "", 501.0, "map-ont", "platform_fallback"),
    ],
)
def test_choose_preset_uses_platform_then_flagged_length_fallback(
    platform: str,
    instrument: str,
    library: str,
    average: float,
    preset: str,
    flag: str,
) -> None:
    decision = choose_preset(platform, instrument, library, average)

    assert decision.preset == preset
    assert decision.flag == flag


@pytest.mark.parametrize(
    ("reported_bytes", "memory_gb", "disk_gib", "flag"),
    [
        (1, 4, 20, ""),
        (1 * GIB, 4, 22, ""),
        (25 * GIB, 4, 310, ""),
        (26 * GIB, 8, 322, ""),
        (100 * GIB, 8, 1210, ""),
        (101 * GIB, 16, 1222, ""),
        (200 * GIB, 16, 2048, "disk_clamped_max"),
        (None, 8, 100, "size_fallback"),
        (0, 8, 100, "size_fallback"),
    ],
)
def test_calculate_resources_pins_size_formula_and_fallbacks(
    reported_bytes: int | None, memory_gb: int, disk_gib: int, flag: str
) -> None:
    config = load_config(PROJECT_ROOT / "config" / "workflow.toml")

    request = calculate_resources(reported_bytes, "ILLUMINA", config.resources)

    assert request.cpus == 2
    assert request.memory_gb == memory_gb
    assert request.disk_kib == disk_gib * GIB // 1024
    assert request.flag == flag


def run_metadata(run: str, **changes: object) -> RunMetadata:
    base = RunMetadata(
        run_accession=run,
        biosample="SAMN1",
        bioproject="PRJNA1",
        submission="SRA1",
        submitter="Center",
        release_date="2024-01-01",
        organism="Homo sapiens",
        sample_name="sample",
        source_name="blood",
        platform="ILLUMINA",
        instrument="NovaSeq",
        library_strategy="WGS",
        library_source="GENOMIC",
        library_selection="RANDOM",
        library_name="lib",
        layout="PE",
        spots=100,
        bases=30_000,
        average_bases_per_read=150.0,
        reported_bytes=1_000_000,
        metadata_status="ok",
        biosample_status="ok",
    )
    return replace(base, **changes)


def test_build_manifest_keeps_missing_metadata_and_deduplicates_smoke_roles() -> None:
    config = load_config(PROJECT_ROOT / "config" / "workflow.toml")
    logan_rows = [
        {
            "run_accession": "SRR000001",
            "references": "densovirus.NC_076998.1,densovirus.PQ335166.1",
            "qualifying_alignment_count": "2",
            "best_mapq": "60",
            "max_aligned_bases": "300",
        },
        {
            "run_accession": "SRR000002",
            "references": "densovirus.OQ835745.1",
            "qualifying_alignment_count": "1",
            "best_mapq": "20",
            "max_aligned_bases": "200",
        },
    ]
    metadata = [
        run_metadata("SRR000001"),
        run_metadata(
            "SRR000002",
            biosample="",
            platform="",
            layout="",
            average_bases_per_read=None,
            reported_bytes=None,
            metadata_status="missing_runinfo",
            biosample_status="missing_biosample",
        ),
    ]

    manifest = build_manifest(logan_rows, metadata, config.resources)
    smoke = select_smoke_runs(manifest)

    assert [row.run_accession for row in manifest] == ["SRR000001", "SRR000002"]
    assert manifest[1].resource_flag == "size_fallback"
    assert manifest[1].preset_flag == "platform_fallback"
    assert manifest[1].cpus == 2
    assert manifest[1].memory_mb == 8 * 1024
    assert manifest[1].disk_kib > 0
    assert len({row.run_accession for row in smoke}) == len(smoke)
    assert {row.run_accession for row in smoke} == {"SRR000001", "SRR000002"}
