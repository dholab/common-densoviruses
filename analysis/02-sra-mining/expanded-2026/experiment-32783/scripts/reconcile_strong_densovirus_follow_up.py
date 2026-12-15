#!/usr/bin/env python3
"""Validate and reconcile strong-densovirus follow-up transactions."""

from __future__ import annotations

import argparse
from pathlib import Path

from densovirus_sra.strong_signal_reconcile import reconcile, write_reconciliation


def arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--project-manifest", type=Path)
    parser.add_argument("--results-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--evidence-dir", type=Path, help="Existing-BAM forensic tables to integrate")
    return parser.parse_args()


def main() -> None:
    args = arguments()
    result = reconcile(args.manifest, args.project_manifest, args.results_root, evidence_dir=args.evidence_dir)
    write_reconciliation(args.output_dir, result)


if __name__ == "__main__":
    main()
