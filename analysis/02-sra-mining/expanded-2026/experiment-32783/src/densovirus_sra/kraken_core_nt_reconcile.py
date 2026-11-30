"""Independent reconciliation of core-nt production result triples."""

from __future__ import annotations

import csv
from pathlib import Path

from .kraken_core_nt_archive import KrakenArchiveValidationError, validate_committed_run
from .kraken_core_nt_method import production_method, production_method_id


TERMINAL_BY_OUTCOME = {
    "classified_with_bracken": "validated_complete_classified_with_bracken",
    "classified_no_species_estimate": "validated_complete_classified_no_species_estimate",
    "zero_classified": "validated_complete_zero_classified",
}


def reconcile_campaign(
    assignments_path: Path,
    results_root: Path,
    *,
    expected_method_id: str | None = None,
    expected_database_lock_sha256: str | None = None,
    expected_container_sha256: str | None = None,
    retained_shards: frozenset[str] | None = None,
) -> list[dict[str, object]]:
    """Return one independently validated reconciliation row per assignment.

    ``checkpoint_disposition`` records experimental scope separately from raw
    transaction validity.  This keeps a planned omission distinguishable from
    a missing result in a retained shard without converting either into a
    biological zero.
    """
    method = production_method()
    method_id = expected_method_id or production_method_id()
    lock_sha = expected_database_lock_sha256 or str(method["database_lock_sha256"])
    container_sha = expected_container_sha256 or str(method["container_sha256"])
    with assignments_path.open(newline="", encoding="utf-8") as handle:
        assignments = list(csv.DictReader(handle, delimiter="\t"))
    database_id = "core-nt-20251015"
    committed_statuses = {
        path.name
        for path in results_root.glob(f"*.{database_id}.kraken.status.json")
    }
    rows: list[dict[str, object]] = []
    for assignment in assignments:
        run = assignment["run_accession"]
        shard = assignment["shard_id"]
        if retained_shards is None:
            disposition = "scope_unspecified"
        elif shard in retained_shards:
            disposition = "included_in_checkpoint"
        else:
            disposition = "not_run_by_design"
        row: dict[str, object] = {
            "shard_id": shard,
            "ordinal": int(assignment["ordinal"]),
            "run_accession": run,
            "checkpoint_disposition": disposition,
            "terminal_state": "unresolved",
            "detail": "missing_or_invalid_commit",
            "input_reads": "",
            "classified_reads": "",
            "unclassified_reads": "",
            "archive_sha256": "",
        }
        if f"{run}.{database_id}.kraken.status.json" not in committed_statuses:
            rows.append(row)
            continue
        try:
            result = validate_committed_run(
                results_root, run, database_id, method_id, lock_sha, container_sha
            )
        except (KrakenArchiveValidationError, OSError, ValueError):
            rows.append(row)
            continue
        row.update(
            terminal_state=TERMINAL_BY_OUTCOME[result.outcome],
            detail="validated",
            input_reads=result.input_reads,
            classified_reads=result.classified_reads,
            unclassified_reads=result.unclassified_reads,
            archive_sha256=result.archive_sha256,
        )
        rows.append(row)
    return rows


def write_reconciliation(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader(); writer.writerows(rows)
