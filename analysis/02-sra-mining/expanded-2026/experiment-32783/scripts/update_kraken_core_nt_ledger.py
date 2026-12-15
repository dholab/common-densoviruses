#!/usr/bin/env python3
"""Initialize or update an atomic Kraken shard progress ledger."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from densovirus_sra.kraken_core_nt_ledger import initialize_ledger, update_run


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    init = commands.add_parser("init")
    init.add_argument("--path", type=Path, required=True)
    init.add_argument("--shard-id", required=True)
    init.add_argument("--manifest", type=Path, required=True)
    init.add_argument("--manifest-sha256", required=True)
    init.add_argument("--method-file", type=Path, required=True)
    init.add_argument("--initial-states", type=Path)
    update = commands.add_parser("set")
    update.add_argument("--path", type=Path, required=True)
    update.add_argument("--run", required=True)
    update.add_argument("--state", required=True)
    update.add_argument("--archive")
    update.add_argument("--exit-code", type=int)
    update.add_argument("--failed-stage")
    args = parser.parse_args()
    if args.command == "init":
        with args.manifest.open(newline="", encoding="utf-8") as handle:
            runs = [row["run_accession"] for row in csv.DictReader(handle, delimiter="\t")]
        method = json.loads(args.method_file.read_text(encoding="utf-8"))
        states = json.loads(args.initial_states.read_text()) if args.initial_states else None
        initialize_ledger(args.path, args.shard_id, str(args.manifest), args.manifest_sha256, method, runs, states)
    else:
        details = {key: value for key, value in {"archive": args.archive, "exit_code": args.exit_code, "failed_stage": args.failed_stage}.items() if value is not None}
        update_run(args.path, args.run, args.state, **details)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
