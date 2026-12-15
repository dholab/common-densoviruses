#!/usr/bin/env python3
"""Reconcile all 768 core-nt production assignments."""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

from densovirus_sra.kraken_core_nt_reconcile import reconcile_campaign, write_reconciliation


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assignments", type=Path, default=Path("campaigns/kraken-core-nt-production/assignments.tsv"))
    parser.add_argument("--results-root", type=Path, default=Path("/staging/groups/oconnor_group/32783/kraken-core-nt/production/kraken-2.1.5-577463de/results"))
    parser.add_argument("--output", type=Path, default=Path("results/kraken-core-nt-project/reconciliation.tsv"))
    args = parser.parse_args()
    rows = reconcile_campaign(
        args.assignments,
        args.results_root,
        retained_shards=frozenset({"core-nt-001", "core-nt-002"}),
    )
    if len(rows) != 768 or len({row["run_accession"] for row in rows}) != 768:
        raise SystemExit("reconciliation scope is not exactly 768 unique runs")
    write_reconciliation(args.output, rows)
    print(dict(Counter(str(row["terminal_state"]) for row in rows)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
