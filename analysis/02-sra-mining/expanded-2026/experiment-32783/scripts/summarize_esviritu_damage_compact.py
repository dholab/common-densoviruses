#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

from densovirus_sra.damage_compact import summarize_canonical_damage


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--damage", type=Path, required=True)
    parser.add_argument("--density", type=Path, required=True)
    parser.add_argument("--by-run", type=Path, required=True)
    parser.add_argument("--by-virus", type=Path, required=True)
    args = parser.parse_args()
    result = summarize_canonical_damage(
        args.damage,
        args.density,
        args.by_run,
        args.by_virus,
    )
    print(
        f"summarized {result['runs']} run-virus pairs and "
        f"{result['viruses']} viruses"
    )


if __name__ == "__main__":
    main()
