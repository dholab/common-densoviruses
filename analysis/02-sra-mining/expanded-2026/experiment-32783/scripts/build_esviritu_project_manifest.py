#!/usr/bin/env python3
"""Build the frozen PRJEB76548 project-wide EsViritu manifest."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
from datetime import datetime, timezone

from densovirus_sra.esviritu_project_manifest import (
    build_project_manifest,
    load_project_resource_policy,
    parse_ena_rows,
    write_project_manifest,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]
ENA_URL = (
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJEB76548"
    "&result=read_run&fields=run_accession,study_accession,secondary_study_accession,"
    "sample_accession,secondary_sample_accession,experiment_accession,library_layout,"
    "library_strategy,library_source,library_selection,instrument_platform,"
    "instrument_model,read_count,base_count,fastq_bytes,fastq_ftp&format=tsv"
    "&download=true"
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        type=Path,
        default=PROJECT_ROOT / "config" / "workflow.toml",
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=PROJECT_ROOT / "inputs" / "prjeb76548-ena-runinfo.tsv",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=PROJECT_ROOT / "manifests" / "prjeb76548-runs.tsv",
    )
    parser.add_argument(
        "--provenance",
        type=Path,
        default=PROJECT_ROOT / "provenance" / "prjeb76548-ena-runinfo.json",
    )
    parser.add_argument("--retrieved-at", help="UTC ISO-8601 retrieval timestamp")
    args = parser.parse_args()

    with args.input.open(encoding="utf-8", newline="") as handle:
        rows = parse_ena_rows(list(csv.DictReader(handle, delimiter="\t")))
    policy = load_project_resource_policy(args.config)
    manifest = build_project_manifest(rows, policy)
    write_project_manifest(manifest, args.output)

    retrieved_at = args.retrieved_at or datetime.fromtimestamp(
        args.input.stat().st_mtime, timezone.utc
    ).isoformat()
    totals = {
        "runs": len(manifest),
        "samples": len({row.sample_accession for row in manifest}),
        "reads": sum(row.original_reads for row in manifest),
        "spots": sum(row.original_spots for row in manifest),
        "bases": sum(row.base_count for row in manifest),
        "fastq_bytes": sum(row.reported_fastq_bytes or 0 for row in manifest),
    }
    largest = max(manifest, key=lambda row: row.reported_fastq_bytes or 0)
    provenance = {
        "source_url": ENA_URL,
        "retrieved_at": retrieved_at,
        "source_sha256": sha256_file(args.input),
        "manifest_sha256": sha256_file(args.output),
        "totals": totals,
        "layout_counts": {"SE": sum(row.layout == "SE" for row in manifest)},
        "average_read_length": {
            "minimum": min(row.average_read_length for row in manifest),
            "maximum": max(row.average_read_length for row in manifest),
        },
        "largest_reported_fastq": {
            "run_accession": largest.run_accession,
            "bytes": largest.reported_fastq_bytes,
            "disk_kib": largest.disk_kib,
            "memory_mb": largest.memory_mb,
        },
        "resource_policy": policy.__dict__,
    }
    args.provenance.parent.mkdir(parents=True, exist_ok=True)
    args.provenance.write_text(
        json.dumps(provenance, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(provenance, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
