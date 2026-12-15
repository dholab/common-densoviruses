from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import pytest

from densovirus_sra.kraken_core_nt_campaign import CampaignError, render_campaign
from densovirus_sra.kraken_core_nt_method import production_method_id


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "manifests/prjeb76548-runs.tsv"
MANIFEST_SHA = "96f8efa3835d206e52fb2b547b3eedc6132beb5eebab4af78b2e3b5eb38b1dbd"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_renders_all_runs_once_into_32_balanced_shards(tmp_path: Path) -> None:
    summary = render_campaign(MANIFEST, tmp_path)

    assignments = rows(tmp_path / "assignments.tsv")
    queue = rows(tmp_path / "queue.tsv")
    accessions = [row["run_accession"] for row in assignments]
    loads = [int(row["total_bases"]) for row in queue]
    largest = max(int(row["base_count"]) for row in assignments)

    assert summary["run_count"] == 768
    assert summary["shard_count"] == 32
    assert len(queue) == 32
    assert {int(row["run_count"]) for row in queue} == {24}
    assert len(accessions) == len(set(accessions)) == 768
    assert max(loads) - min(loads) <= largest
    assert any(
        row["shard_id"] == "core-nt-001" and row["run_accession"] == "ERR13760016"
        for row in assignments
    )
    for row in queue:
        shard = tmp_path / row["shard_manifest"]
        assert sha(shard) == row["shard_manifest_sha256"]


def test_manifest_row_order_does_not_change_assignments(tmp_path: Path) -> None:
    original = tmp_path / "a"
    reordered_manifest = tmp_path / "reordered.tsv"
    lines = MANIFEST.read_text(encoding="utf-8").splitlines()
    reordered_manifest.write_text("\n".join([lines[0], *reversed(lines[1:])]) + "\n")
    reordered = tmp_path / "b"

    render_campaign(MANIFEST, original)
    render_campaign(
        reordered_manifest,
        reordered,
        expected_manifest_sha256=sha(reordered_manifest),
    )

    assert (original / "assignments.tsv").read_text() == (
        reordered / "assignments.tsv"
    ).read_text()


def test_metadata_pins_input_and_method(tmp_path: Path) -> None:
    render_campaign(MANIFEST, tmp_path)

    metadata = json.loads((tmp_path / "run_metadata.json").read_text())
    method = json.loads((tmp_path / "method.json").read_text())

    assert metadata["source_manifest_sha256"] == MANIFEST_SHA
    assert metadata["method_id"] == production_method_id()
    assert metadata["shard_count"] == 32
    assert method["method_id"] == production_method_id()
    submit = (tmp_path / "map.sub").read_text()
    assert "max_materialize = 4" in submit
    assert "request_cpus = 8" in submit
    assert f"from {tmp_path / 'queue.condor'}" in submit
    assert len((tmp_path / "queue.condor").read_text().splitlines()) == 32
    pilot = (tmp_path / "pilot-001.sub").read_text()
    assert "max_materialize = 1" in pilot
    assert f"from {tmp_path / 'pilot-001.condor'}" in pilot
    assert len((tmp_path / "pilot-001.condor").read_text().splitlines()) == 1


def test_renders_conservative_queue_for_remaining_31_shards(tmp_path: Path) -> None:
    render_campaign(MANIFEST, tmp_path)

    queue_lines = (tmp_path / "remaining-31.condor").read_text().splitlines()
    submit = (tmp_path / "remaining-31.sub").read_text()

    assert len(queue_lines) == 31
    assert queue_lines[0].startswith("core-nt-002\t")
    assert queue_lines[-1].startswith("core-nt-032\t")
    assert all(not line.startswith("core-nt-001\t") for line in queue_lines)
    assert "max_materialize = 1" in submit
    assert "max_idle = 1" in submit
    assert f"from {tmp_path / 'remaining-31.condor'}" in submit


def test_rejects_wrong_frozen_manifest(tmp_path: Path) -> None:
    changed = tmp_path / "changed.tsv"
    changed.write_bytes(MANIFEST.read_bytes() + b"\n")

    with pytest.raises(CampaignError, match="checksum"):
        render_campaign(changed, tmp_path / "out")
