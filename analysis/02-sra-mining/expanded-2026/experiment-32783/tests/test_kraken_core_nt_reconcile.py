from __future__ import annotations

import csv
from pathlib import Path

import densovirus_sra.kraken_core_nt_reconcile as reconcile_module
from densovirus_sra.kraken_core_nt_reconcile import reconcile_campaign

from test_kraken_core_nt_archive import CONTAINER, DB_LOCK, METHOD, RUN, build_entry


def write_assignments(path: Path, runs: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["shard_id", "ordinal", "run_accession"], delimiter="\t")
        writer.writeheader()
        for index, run in enumerate(runs, 1):
            writer.writerow({"shard_id": "core-nt-001", "ordinal": index, "run_accession": run})


def test_reconciliation_validates_commits_and_keeps_missing_unresolved(tmp_path: Path) -> None:
    results = tmp_path / "results"
    results.mkdir()
    build_entry(results, "core-nt-20251015")
    assignments = tmp_path / "assignments.tsv"
    write_assignments(assignments, [RUN, "ERR99999999"])

    rows = reconcile_campaign(
        assignments,
        results,
        expected_method_id=METHOD,
        expected_database_lock_sha256=DB_LOCK,
        expected_container_sha256=CONTAINER,
    )

    assert rows[0]["terminal_state"] == "validated_complete_classified_with_bracken"
    assert rows[0]["classified_reads"] == 1
    assert rows[1]["terminal_state"] == "unresolved"
    assert rows[1]["detail"] == "missing_or_invalid_commit"


def test_reconciliation_does_not_probe_missing_status_paths(
    tmp_path: Path, monkeypatch
) -> None:
    results = tmp_path / "results"
    results.mkdir()
    build_entry(results, "core-nt-20251015")
    assignments = tmp_path / "assignments.tsv"
    missing_run = "ERR99999999"
    write_assignments(assignments, [RUN, missing_run])
    original = reconcile_module.validate_committed_run

    def reject_missing_probe(results_root: Path, run: str, *args: object):
        if run == missing_run:
            raise AssertionError("reconciliation probed a known-missing status path")
        return original(results_root, run, *args)

    monkeypatch.setattr(reconcile_module, "validate_committed_run", reject_missing_probe)

    rows = reconcile_campaign(
        assignments,
        results,
        expected_method_id=METHOD,
        expected_database_lock_sha256=DB_LOCK,
        expected_container_sha256=CONTAINER,
    )

    assert rows[1]["terminal_state"] == "unresolved"
    assert rows[1]["detail"] == "missing_or_invalid_commit"


def test_reconciliation_records_checkpoint_scope_without_hiding_raw_state(tmp_path: Path) -> None:
    results = tmp_path / "results"
    results.mkdir()
    assignments = tmp_path / "assignments.tsv"
    with assignments.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["shard_id", "ordinal", "run_accession"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerow(
            {"shard_id": "core-nt-002", "ordinal": 1, "run_accession": "ERR00000001"}
        )
        writer.writerow(
            {"shard_id": "core-nt-003", "ordinal": 1, "run_accession": "ERR00000002"}
        )

    rows = reconcile_campaign(
        assignments,
        results,
        expected_method_id=METHOD,
        expected_database_lock_sha256=DB_LOCK,
        expected_container_sha256=CONTAINER,
        retained_shards=frozenset({"core-nt-001", "core-nt-002"}),
    )

    assert rows[0]["checkpoint_disposition"] == "included_in_checkpoint"
    assert rows[1]["checkpoint_disposition"] == "not_run_by_design"
    assert rows[0]["terminal_state"] == rows[1]["terminal_state"] == "unresolved"
    assert rows[0]["detail"] == rows[1]["detail"] == "missing_or_invalid_commit"
