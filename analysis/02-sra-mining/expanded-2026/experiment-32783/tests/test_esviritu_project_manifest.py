import csv
from dataclasses import replace
from pathlib import Path

import pytest

from densovirus_sra.esviritu_project_manifest import (
    ENARun,
    ProjectResourcePolicy,
    build_project_manifest,
    calculate_project_resources,
    load_project_resource_policy,
    parse_ena_rows,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]
GIB = 1024**3


def _run(run_accession: str = "ERR000001", **changes: object) -> ENARun:
    row = ENARun(
        run_accession=run_accession,
        study_accession="PRJEB76548",
        secondary_study_accession="ERP161059",
        sample_accession="SAMEA1",
        secondary_sample_accession="ERS1",
        experiment_accession="ERX1",
        observed_layout="SINGLE",
        library_strategy="Targeted-Capture",
        library_source="GENOMIC",
        library_selection="RANDOM",
        instrument_platform="ILLUMINA",
        instrument_model="Illumina HiSeq 4000",
        read_count=1_000_000,
        base_count=76_000_000,
        fastq_bytes=40_000_000,
        fastq_ftp="ftp.sra.ebi.ac.uk/example.fastq.gz",
    )
    return replace(row, **changes)


def test_calculate_resources_accounts_for_both_passes_archives_and_markdup() -> None:
    policy = load_project_resource_policy(PROJECT_ROOT / "config" / "workflow.toml")

    request = calculate_project_resources(_run(), policy)

    assert request.cpus == 4
    assert request.memory_mb == 24 * 1024
    assert request.disk_kib >= 30 * GIB // 1024
    assert request.estimated_uncompressed_fastq_bytes >= 3 * 76_000_000
    assert request.estimated_two_pass_work_bytes == (
        2 * request.estimated_uncompressed_fastq_bytes
    )
    assert request.estimated_two_archive_bytes == 2 * 40_000_000
    assert request.estimated_markdup_scratch_bytes == (
        2 * request.estimated_uncompressed_fastq_bytes
    )


def test_missing_size_uses_explicit_fallback() -> None:
    request = calculate_project_resources(
        _run(fastq_bytes=None), ProjectResourcePolicy()
    )

    assert request.resource_flag == "fastq_size_fallback"
    assert request.disk_kib == 100 * GIB // 1024
    assert request.memory_mb == 24 * 1024


def test_builder_rejects_scope_duplicates_counts_and_unknown_layout() -> None:
    rows = [_run(f"ERR{index:06d}") for index in range(768)]

    with pytest.raises(ValueError, match="PRJEB76548"):
        build_project_manifest(
            [replace(rows[0], study_accession="PRJEB00000"), *rows[1:]],
            ProjectResourcePolicy(),
        )
    with pytest.raises(ValueError, match="duplicate"):
        build_project_manifest([rows[0], rows[0], *rows[2:]], ProjectResourcePolicy())
    with pytest.raises(ValueError, match="exactly 768"):
        build_project_manifest(rows[:-1], ProjectResourcePolicy())
    with pytest.raises(ValueError, match="unknown layout"):
        build_project_manifest(
            [replace(rows[0], observed_layout=""), *rows[1:]],
            ProjectResourcePolicy(),
        )


@pytest.mark.parametrize("field", ["read_count", "base_count"])
def test_builder_rejects_nonpositive_denominators(field: str) -> None:
    rows = [_run(f"ERR{index:06d}") for index in range(768)]
    rows[0] = replace(rows[0], **{field: 0})

    with pytest.raises(ValueError, match=field):
        build_project_manifest(rows, ProjectResourcePolicy())


def test_frozen_ena_response_builds_exact_project_manifest() -> None:
    source = PROJECT_ROOT / "inputs" / "prjeb76548-ena-runinfo.tsv"
    with source.open(encoding="utf-8", newline="") as handle:
        raw_rows = list(csv.DictReader(handle, delimiter="\t"))

    rows = parse_ena_rows(raw_rows)
    manifest = build_project_manifest(rows, ProjectResourcePolicy())

    assert len(manifest) == 768
    assert len({row.run_accession for row in manifest}) == 768
    assert len({row.sample_accession for row in manifest}) == 732
    assert {row.layout for row in manifest} == {"SE"}
    assert {row.observed_layout for row in manifest} == {"SINGLE"}
    assert {row.library_strategy for row in manifest} == {"Targeted-Capture"}
    assert sum(row.original_spots for row in manifest) == 15_651_044_337
    assert sum(row.original_reads for row in manifest) == 15_651_044_337
    assert sum(row.base_count for row in manifest) == 1_189_479_369_612
    assert sum(row.reported_fastq_bytes or 0 for row in manifest) == 534_946_246_849
    assert {row.average_read_length for row in manifest} == {76.0}

    largest = max(manifest, key=lambda row: row.reported_fastq_bytes or 0)
    assert largest.run_accession == "ERR13760016"
    assert largest.reported_fastq_bytes == 1_307_214_970
    assert largest.base_count == 3_100_288_520
    assert largest.original_reads == 40_793_270
    assert largest.cpus == 4
    assert largest.memory_mb == 24 * 1024
    assert largest.disk_kib >= 30 * GIB // 1024
