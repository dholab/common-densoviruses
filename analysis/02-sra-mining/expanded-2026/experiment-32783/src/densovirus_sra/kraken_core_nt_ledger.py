"""Atomic, non-authoritative progress ledgers for Kraken shard workers."""

from __future__ import annotations

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import tempfile
from typing import Any


COMPLETE_STATES = {"published", "skipped_previously_validated"}
UNRESOLVED_STATES = {"failed_retryable", "failed_terminal", "deferred"}


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _atomic_write(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, sort_keys=True)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
        try:
            parent = os.open(path.parent, os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
            try:
                os.fsync(parent)
            finally:
                os.close(parent)
        except OSError:
            pass
    finally:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass


def _totals(runs: dict[str, dict[str, Any]]) -> dict[str, int]:
    states = [entry["state"] for entry in runs.values()]
    return {
        "pending": sum(state == "pending" for state in states),
        "published": sum(state == "published" for state in states),
        "skipped": sum(state == "skipped_previously_validated" for state in states),
        "unresolved": sum(state in UNRESOLVED_STATES for state in states),
    }


def _overall(totals: dict[str, int]) -> str:
    if totals["pending"]:
        return "running"
    if totals["unresolved"]:
        return "complete_with_unresolved"
    return "complete"


def initialize_ledger(
    path: Path,
    shard_id: str,
    shard_manifest: str,
    shard_manifest_sha256: str,
    method: dict[str, Any],
    run_accessions: list[str],
    initial_states: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Replace mutable state from authoritative inputs and validated commits."""
    now = _now()
    states = initial_states or {}
    runs = {
        run: {"state": "pending", "updated_at": now, **states.get(run, {})}
        for run in run_accessions
    }
    totals = _totals(runs)
    payload = {
        "schema": "kraken-core-nt-shard-ledger-v1",
        "shard_id": shard_id,
        "shard_manifest": shard_manifest,
        "shard_manifest_sha256": shard_manifest_sha256,
        "method_id": method["method_id"],
        "database_id": method["database_id"],
        "database_lock_sha256": method["database_lock_sha256"],
        "container_sha256": method["container_sha256"],
        "started_at": now,
        "updated_at": now,
        "state": _overall(totals),
        "totals": totals,
        "runs": runs,
    }
    _atomic_write(path, payload)
    return payload


def update_run(path: Path, run_accession: str, state: str, **details: Any) -> dict[str, Any]:
    """Atomically update one run and recompute ledger totals."""
    payload = json.loads(path.read_text(encoding="utf-8"))
    if run_accession not in payload["runs"]:
        raise KeyError(run_accession)
    now = _now()
    payload["runs"][run_accession] = {"state": state, "updated_at": now, **details}
    payload["updated_at"] = now
    payload["totals"] = _totals(payload["runs"])
    payload["state"] = _overall(payload["totals"])
    _atomic_write(path, payload)
    return payload
