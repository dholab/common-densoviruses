"""Select unresolved production runs and size their recovery jobs."""

from __future__ import annotations

import math
from typing import Mapping, Sequence


GIB = 1024**3


def recovery_disk_kib(
    original_disk_kib: int,
    bases: int,
    *,
    multiplier: int = 6,
    overhead_gib: int = 20,
    maximum_gib: int = 2048,
) -> int:
    """Return a conservative scratch request derived from uncompressed bases."""

    if original_disk_kib < 0 or bases < 0:
        raise ValueError("disk and base counts must be nonnegative")
    base_aware_bytes = multiplier * bases + overhead_gib * GIB
    requested_bytes = max(original_disk_kib * 1024, base_aware_bytes)
    return math.ceil(min(requested_bytes, maximum_gib * GIB) / 1024)


def select_recovery_rows(
    queue_rows: Sequence[Mapping[str, str]],
    *,
    bases_by_run: Mapping[str, int],
    candidate_runs: set[str],
    completed_runs: set[str],
    active_runs: set[str],
) -> list[dict[str, str]]:
    """Return recovery candidates in original queue order with revised disk."""

    queued_runs = {row["run_accession"] for row in queue_rows}
    unknown = sorted(candidate_runs - queued_runs)
    if unknown:
        raise ValueError(f"recovery candidates absent from production queue: {', '.join(unknown)}")

    selected: list[dict[str, str]] = []
    for source in queue_rows:
        run = source["run_accession"]
        if run not in candidate_runs or run in completed_runs or run in active_runs:
            continue
        if run not in bases_by_run:
            raise ValueError(f"missing base count for recovery candidate: {run}")
        row = dict(source)
        row["disk_kib"] = str(
            recovery_disk_kib(int(row["disk_kib"]), bases_by_run[run])
        )
        row["resource_flag"] = "recovery_base_aware_disk"
        selected.append(row)
    return selected
