from __future__ import annotations

import json
from pathlib import Path

from densovirus_sra.kraken_core_nt_ledger import initialize_ledger, update_run


METHOD = {
    "method_id": "a" * 64,
    "database_id": "core-nt-20251015",
    "database_lock_sha256": "b" * 64,
    "container_sha256": "c" * 64,
}


def test_initializes_ordered_atomic_ledger(tmp_path: Path) -> None:
    path = tmp_path / "core-nt-001.json"

    initialize_ledger(
        path,
        "core-nt-001",
        "shards/core-nt-001.tsv",
        "d" * 64,
        METHOD,
        ["ERR1", "ERR2"],
    )

    payload = json.loads(path.read_text())
    assert payload["state"] == "running"
    assert list(payload["runs"]) == ["ERR1", "ERR2"]
    assert payload["runs"]["ERR1"]["state"] == "pending"
    assert not list(tmp_path.glob("*.tmp"))


def test_update_recomputes_totals_and_terminal_state(tmp_path: Path) -> None:
    path = tmp_path / "core-nt-001.json"
    initialize_ledger(path, "core-nt-001", "s.tsv", "d" * 64, METHOD, ["ERR1", "ERR2"])

    update_run(path, "ERR1", "skipped_previously_validated", archive="ERR1.tar.gz")
    update_run(path, "ERR2", "failed_retryable", exit_code=10, failed_stage="prefetch")

    payload = json.loads(path.read_text())
    assert payload["totals"] == {"pending": 0, "published": 0, "skipped": 1, "unresolved": 1}
    assert payload["state"] == "complete_with_unresolved"
    assert payload["runs"]["ERR2"]["failed_stage"] == "prefetch"


def test_reinitialization_replaces_corrupt_mutable_ledger(tmp_path: Path) -> None:
    path = tmp_path / "core-nt-001.json"
    path.write_text("not json\n")

    initialize_ledger(path, "core-nt-001", "s.tsv", "d" * 64, METHOD, ["ERR1"])

    assert json.loads(path.read_text())["runs"]["ERR1"]["state"] == "pending"
