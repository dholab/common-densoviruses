from __future__ import annotations

import csv
import hashlib
import io
import json
from pathlib import Path
import tarfile

import pytest

from densovirus_sra.esviritu_project_summary import summarize_project


PASSES = ("sensitivity", "host_filtered")


def write_manifest(path: Path, duplicate: bool = False) -> None:
    rows = [
        ("ERR13760299", "SE", 100, 100),
        ("ERR13760302", "PE", 50, 100),
        ("ERR13760016", "SE", 100, 100),
    ]
    if duplicate:
        rows[2] = rows[0]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["run_accession", "layout", "original_spots", "original_reads", "base_count"])
        for run, layout, spots, reads in rows:
            writer.writerow([run, layout, spots, reads, 7600])


def add_bytes(handle: tarfile.TarFile, name: str, payload: str) -> None:
    data = payload.encode()
    info = tarfile.TarInfo(name)
    info.size = len(data)
    handle.addfile(info, io.BytesIO(data))


def create_entry(
    results: Path,
    run: str,
    pass_name: str,
    *,
    state: str,
    spots: int,
    reads: int,
    templates: int = 0,
    assignments: int = 0,
    filtered_reads: int = 0,
) -> None:
    sample = f"{run}_{pass_name}"
    archive = results / f"{run}.{pass_name}.esviritu-lge.tar.gz"
    results.mkdir(parents=True, exist_ok=True)
    manifest = {
        "run_accession": run,
        "pass": pass_name,
        "sample": sample,
        "state": state,
        "denominators": {
            "original_spots": spots,
            "original_reads": reads,
            "base_count": 7600,
        },
    }
    detection_header = (
        "sample_ID\tName\tAccession\tAssembly\tAsm_length\tfamily\tgenus\tspecies\t"
        "subspecies\tRPKMF\tread_count\tcovered_bases\tmean_coverage\t"
        "avg_read_identity\tconsensus_ref_identity\tfiltered_reads_in_sample\n"
    )
    detection = detection_header
    if state == "complete":
        detection += (
            f"{sample}\tVirus\tACC1.1\tASM1\t1000\tFam\tGen\tSpecies\tSub\t1.5\t"
            f"{assignments}\t100\t2.0\t0.99\t0.98\t{filtered_reads}\n"
        )
    accession = (
        "accession\tassembly\tscreen\tincluded_alignments\tdistinct_templates\t"
        "eligible_5p_alignments\teligible_3p_alignments\n"
        f"ACC1.1\tASM1\traw\t{assignments}\t{templates}\t{templates}\t{templates}\n"
    )
    terminal = (
        "entity_type\tentity_id\tscreen\tend\tposition\treference_base\tread_base\t"
        "count\topportunities\tfrequency\n"
        "accession\tACC1.1\traw\t5p\t1\tC\tT\t2\t10\t0.2\n"
        "assembly\tASM1\traw\t5p\t1\tC\tT\t2\t10\t0.2\n"
    )
    with tarfile.open(archive, "w:gz") as handle:
        add_bytes(handle, f"{sample}/manifest.json", json.dumps(manifest))
        add_bytes(handle, f"{sample}/{sample}.detected_virus.info.tsv", detection)
        add_bytes(handle, f"{sample}/damage/raw/accession-summary.tsv", accession)
        add_bytes(handle, f"{sample}/damage/raw/terminal-substitutions.tsv", terminal)
        add_bytes(
            handle,
            f"{sample}/damage/coordinate_deduplicated/terminal-substitutions.tsv",
            terminal.replace("\traw\t", "\tcoordinate_deduplicated\t"),
        )
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    Path(f"{archive}.sha256").write_text(f"{digest}  {archive.name}\n", encoding="utf-8")
    (results / f"{run}.{pass_name}.status.json").write_text(
        json.dumps(
            {
                "run_accession": run,
                "pass": pass_name,
                "state": state,
                "archive": archive.name,
                "archive_sha256": digest,
            }
        ),
        encoding="utf-8",
    )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_aggregates_density_damage_and_nonbiological_states(tmp_path: Path) -> None:
    manifest = tmp_path / "manifest.tsv"
    results = tmp_path / "results"
    output = tmp_path / "summary"
    write_manifest(manifest)
    create_entry(results, "ERR13760016", "sensitivity", state="complete", spots=100, reads=100, templates=20, assignments=30, filtered_reads=60)
    create_entry(results, "ERR13760299", "sensitivity", state="complete", spots=100, reads=100, templates=10, assignments=20, filtered_reads=50)
    create_entry(results, "ERR13760302", "sensitivity", state="complete", spots=50, reads=100, templates=2, assignments=10, filtered_reads=40)
    create_entry(results, "ERR13760299", "host_filtered", state="no_hits", spots=100, reads=100)
    (results / "ERR13760302.host_filtered.status.json").write_text(
        json.dumps({"run_accession": "ERR13760302", "pass": "host_filtered", "state": "failed"}),
        encoding="utf-8",
    )

    summary = summarize_project(manifest, results, output)

    assert summary.entries == 6
    status_rows = read_tsv(output / "entry-status.tsv")
    status = {(row["run_accession"], row["pass"]): row["state"] for row in status_rows}
    assert status[("ERR13760299", "host_filtered")] == "no_hits"
    assert status[("ERR13760302", "host_filtered")] == "failed"
    assert status[("ERR13760016", "host_filtered")] == "pending"
    assert all(row["message"] for row in status_rows)

    density = read_tsv(output / "virus-density.tsv")
    assert len(density) == 3
    priority = next(row for row in density if row["run_accession"] == "ERR13760299")
    assert priority["templates_per_million_original_spots"] == "100000.000000"
    assert priority["assignments_per_million_original_reads"] == "200000.000000"
    assert priority["assignments_per_million_pass_filtered_reads"] == "400000.000000"
    assert priority["esviritu_rpkmf"] == "1.5"
    assert priority["template_density_rank"] == "2"
    paired = next(row for row in density if row["run_accession"] == "ERR13760302")
    assert paired["original_spots"] == "50"
    assert paired["original_reads"] == "100"
    assert paired["templates_per_million_original_spots"] == "40000.000000"
    assert paired["template_density_rank"] == "3"
    assert not any(row["pass"] == "host_filtered" for row in density)

    damage = read_tsv(output / "damage-summary.tsv")
    assert {row["entity_type"] for row in damage} == {"accession", "assembly"}
    assert {row["screen"] for row in damage} == {"raw", "coordinate_deduplicated"}


def test_rejects_duplicate_runs_and_manifest_denominator_disagreement(tmp_path: Path) -> None:
    manifest = tmp_path / "manifest.tsv"
    write_manifest(manifest, duplicate=True)
    with pytest.raises(ValueError, match="duplicate"):
        summarize_project(manifest, tmp_path / "results", tmp_path / "out")

    write_manifest(manifest)
    create_entry(
        tmp_path / "results",
        "ERR13760299",
        "sensitivity",
        state="complete",
        spots=999,
        reads=100,
        templates=1,
        assignments=1,
        filtered_reads=1,
    )
    with pytest.raises(ValueError, match="denominator"):
        summarize_project(manifest, tmp_path / "results", tmp_path / "out2")
