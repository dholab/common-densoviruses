"""Streaming BAM-native summaries for an exploratory ancient-DNA screen."""

from __future__ import annotations

import json
import re
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Mapping, TextIO


CANONICAL_BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def read_fasta(path: Path) -> dict[str, str]:
    """Load a small FASTA into an insertion-ordered name-to-sequence mapping."""

    references: dict[str, list[str]] = {}
    name: str | None = None
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if not name or name in references:
                    raise ValueError(f"invalid or duplicate FASTA name: {name!r}")
                references[name] = []
            elif name is None:
                raise ValueError("FASTA sequence appears before its header")
            else:
                references[name].append(line.upper())
    if not references:
        raise ValueError("FASTA contains no references")
    return {key: "".join(parts) for key, parts in references.items()}


def _cigar_operations(cigar: str) -> list[tuple[int, str]]:
    operations = [(int(length), operation) for length, operation in CIGAR_RE.findall(cigar)]
    if cigar == "*" or "".join(f"{n}{op}" for n, op in operations) != cigar:
        raise ValueError(f"unsupported or malformed CIGAR: {cigar}")
    return operations


def _aligned_pairs(
    pos: int, cigar: str, sequence: str, qualities: str, reference: str
) -> tuple[list[tuple[int, str, str, int | None]], int, bool, bool]:
    """Return reference-coordinate/base pairs and the total soft-clipped bases."""

    ref_index = pos - 1
    read_index = 0
    pairs: list[tuple[int, str, str, int | None]] = []
    soft_clipped = 0
    operations = _cigar_operations(cigar)
    left_clipped = operations[0][1] in "SH"
    right_clipped = operations[-1][1] in "SH"
    for length, operation in operations:
        if operation in "M=X":
            for offset in range(length):
                coordinate = ref_index + offset
                if coordinate >= len(reference) or read_index + offset >= len(sequence):
                    raise ValueError("alignment extends beyond reference or read sequence")
                pairs.append(
                    (
                        coordinate,
                        reference[coordinate],
                        sequence[read_index + offset].upper(),
                        None if qualities == "*" else ord(qualities[read_index + offset]) - 33,
                    )
                )
            ref_index += length
            read_index += length
        elif operation in "IS":
            if operation == "S":
                soft_clipped += length
            read_index += length
        elif operation in "DN":
            ref_index += length
        elif operation in "HP":
            continue
    if read_index != len(sequence):
        raise ValueError(
            f"CIGAR consumes {read_index} read bases but sequence has {len(sequence)}"
        )
    return pairs, soft_clipped, left_clipped, right_clipped


@dataclass
class AuthenticitySummary:
    min_mapq: int
    terminal_positions: int
    total_records: int = 0
    included_alignments: int = 0
    low_mapq_primary: int = 0
    secondary_alignments: int = 0
    supplementary_alignments: int = 0
    unmapped_records: int = 0
    soft_clipped_bases: int = 0
    strand_counts: dict[str, int] = field(
        default_factory=lambda: {"forward": 0, "reverse": 0}
    )
    read_length_counts: Counter[int] = field(default_factory=Counter)
    aligned_length_counts: Counter[int] = field(default_factory=Counter)
    mapq_counts: Counter[int] = field(default_factory=Counter)
    edit_distance_counts: Counter[int] = field(default_factory=Counter)
    read_name_counts: Counter[str] = field(default_factory=Counter)
    terminal_counts: Counter[tuple[str, int, str, str]] = field(default_factory=Counter)
    terminal_opportunities: Counter[tuple[str, int, str]] = field(default_factory=Counter)
    terminal_quality_sums: Counter[tuple[str, int, str, str]] = field(default_factory=Counter)
    terminal_quality_counts: Counter[tuple[str, int, str, str]] = field(default_factory=Counter)
    opportunity_quality_sums: Counter[tuple[str, int, str]] = field(default_factory=Counter)
    opportunity_quality_counts: Counter[tuple[str, int, str]] = field(default_factory=Counter)
    terminal_eligible_alignments: dict[str, int] = field(
        default_factory=lambda: {"5p": 0, "3p": 0}
    )
    coverage_by_reference: dict[str, list[int]] = field(default_factory=dict)

    @property
    def coverage(self) -> list[int]:
        """Convenience accessor for tests and single-reference analyses."""

        if len(self.coverage_by_reference) != 1:
            raise ValueError("coverage is ambiguous for a multi-reference analysis")
        return next(iter(self.coverage_by_reference.values()))

    @property
    def distinct_read_names(self) -> int:
        return len(self.read_name_counts)

    @property
    def repeated_read_names(self) -> int:
        return sum(count > 1 for count in self.read_name_counts.values())

    @property
    def max_read_name_multiplicity(self) -> int:
        return max(self.read_name_counts.values(), default=0)

    def terminal_rows(self) -> list[list[str]]:
        rows: list[list[str]] = []
        for end in ("5p", "3p"):
            for position in range(1, self.terminal_positions + 1):
                for ref_base in CANONICAL_BASES:
                    opportunities = self.terminal_opportunities[(end, position, ref_base)]
                    for read_base in CANONICAL_BASES:
                        if read_base == ref_base:
                            continue
                        count = self.terminal_counts[(end, position, ref_base, read_base)]
                        frequency = (
                            f"{count / opportunities:.8g}" if opportunities else "NA"
                        )
                        substitution_quality_count = self.terminal_quality_counts[
                            (end, position, ref_base, read_base)
                        ]
                        mean_substitution_quality = (
                            f"{self.terminal_quality_sums[(end, position, ref_base, read_base)] / substitution_quality_count:.8g}"
                            if substitution_quality_count
                            else "NA"
                        )
                        opportunity_quality_count = self.opportunity_quality_counts[
                            (end, position, ref_base)
                        ]
                        mean_opportunity_quality = (
                            f"{self.opportunity_quality_sums[(end, position, ref_base)] / opportunity_quality_count:.8g}"
                            if opportunity_quality_count
                            else "NA"
                        )
                        rows.append(
                            [
                                end,
                                str(position),
                                ref_base,
                                read_base,
                                str(count),
                                str(opportunities),
                                frequency,
                                mean_substitution_quality,
                                mean_opportunity_quality,
                            ]
                        )
        return rows

    def as_dict(self) -> dict[str, object]:
        coverage_summary: dict[str, dict[str, float | int]] = {}
        for reference, depths in self.coverage_by_reference.items():
            covered = sum(depth > 0 for depth in depths)
            coverage_summary[reference] = {
                "reference_length": len(depths),
                "covered_bases": covered,
                "breadth_fraction": covered / len(depths) if depths else 0.0,
                "mean_depth": sum(depths) / len(depths) if depths else 0.0,
                "maximum_depth": max(depths, default=0),
            }
        return {
            "filters": {
                "primary_alignments_only": True,
                "minimum_mapq": self.min_mapq,
                "terminal_positions": self.terminal_positions,
            },
            "record_counts": {
                "total": self.total_records,
                "included_primary": self.included_alignments,
                "low_mapq_primary": self.low_mapq_primary,
                "secondary": self.secondary_alignments,
                "supplementary": self.supplementary_alignments,
                "unmapped": self.unmapped_records,
            },
            "strand_counts": self.strand_counts,
            "soft_clipped_bases": self.soft_clipped_bases,
            "terminal_eligible_alignments": self.terminal_eligible_alignments,
            "read_names": {
                "distinct": self.distinct_read_names,
                "repeated": self.repeated_read_names,
                "maximum_multiplicity": self.max_read_name_multiplicity,
            },
            "coverage": coverage_summary,
        }


def analyze_sam(
    lines: Iterable[str],
    references: Mapping[str, str],
    *,
    min_mapq: int = 20,
    terminal_positions: int = 10,
) -> AuthenticitySummary:
    """Analyze SAM records without retaining individual-read data."""

    result = AuthenticitySummary(
        min_mapq=min_mapq,
        terminal_positions=terminal_positions,
        coverage_by_reference={name: [0] * len(sequence) for name, sequence in references.items()},
    )
    for raw_line in lines:
        if not raw_line or raw_line.startswith("@"):
            continue
        fields = raw_line.rstrip("\r\n").split("\t")
        if len(fields) < 11:
            raise ValueError("SAM alignment line has fewer than eleven fields")
        result.total_records += 1
        qname, flag_text, reference_name, pos_text, mapq_text, cigar = fields[:6]
        flag = int(flag_text)
        if flag & 0x4:
            result.unmapped_records += 1
            continue
        if flag & 0x100:
            result.secondary_alignments += 1
            continue
        if flag & 0x800:
            result.supplementary_alignments += 1
            continue
        mapq = int(mapq_text)
        if mapq < min_mapq:
            result.low_mapq_primary += 1
            continue
        if reference_name not in references:
            raise ValueError(f"SAM reference absent from FASTA: {reference_name}")

        sequence = fields[9].upper()
        pairs, soft_clipped, left_clipped, right_clipped = _aligned_pairs(
            int(pos_text), cigar, sequence, fields[10], references[reference_name]
        )
        result.included_alignments += 1
        result.soft_clipped_bases += soft_clipped
        result.strand_counts["reverse" if flag & 0x10 else "forward"] += 1
        result.read_length_counts[len(sequence)] += 1
        result.aligned_length_counts[len(pairs)] += 1
        result.mapq_counts[mapq] += 1
        result.read_name_counts[qname] += 1
        for tag in fields[11:]:
            if tag.startswith("NM:i:"):
                result.edit_distance_counts[int(tag[5:])] += 1
                break
        for coordinate, _, _, _ in pairs:
            result.coverage_by_reference[reference_name][coordinate] += 1

        molecular_pairs = [(ref.upper(), read.upper(), quality) for _, ref, read, quality in pairs]
        if flag & 0x10:
            molecular_pairs = [
                (ref.translate(COMPLEMENT), read.translate(COMPLEMENT), quality)
                for ref, read, quality in reversed(molecular_pairs)
            ]
        molecular_end_clipped = {
            "5p": right_clipped if flag & 0x10 else left_clipped,
            "3p": left_clipped if flag & 0x10 else right_clipped,
        }
        ends = {}
        if not molecular_end_clipped["5p"]:
            ends["5p"] = molecular_pairs[:terminal_positions]
        if not molecular_end_clipped["3p"]:
            ends["3p"] = list(reversed(molecular_pairs[-terminal_positions:]))
        for end, end_pairs in ends.items():
            result.terminal_eligible_alignments[end] += 1
            for position, (ref_base, read_base, quality) in enumerate(end_pairs, start=1):
                if ref_base not in CANONICAL_BASES or read_base not in CANONICAL_BASES:
                    continue
                result.terminal_opportunities[(end, position, ref_base)] += 1
                result.terminal_counts[(end, position, ref_base, read_base)] += 1
                if quality is not None:
                    result.opportunity_quality_sums[(end, position, ref_base)] += quality
                    result.opportunity_quality_counts[(end, position, ref_base)] += 1
                    result.terminal_quality_sums[(end, position, ref_base, read_base)] += quality
                    result.terminal_quality_counts[(end, position, ref_base, read_base)] += 1
    return result


def _write_tsv(path: Path, header: list[str], rows: Iterable[list[str]]) -> None:
    with path.open("w") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(row) + "\n")


def write_outputs(result: AuthenticitySummary, output_dir: Path) -> None:
    """Write aggregate, Git-friendly outputs for an authenticity screen."""

    output_dir.mkdir(parents=True, exist_ok=True)
    with (output_dir / "summary.json").open("w") as handle:
        json.dump(result.as_dict(), handle, indent=2, sort_keys=True)
        handle.write("\n")
    _write_tsv(
        output_dir / "terminal-substitutions.tsv",
        [
            "end",
            "position",
            "reference_base",
            "read_base",
            "count",
            "opportunities",
            "frequency",
            "mean_substitution_base_quality",
            "mean_opportunity_base_quality",
        ],
        result.terminal_rows(),
    )
    length_rows: list[list[str]] = []
    for metric, counts in (
        ("read_length", result.read_length_counts),
        ("aligned_length", result.aligned_length_counts),
        ("mapq", result.mapq_counts),
        ("edit_distance", result.edit_distance_counts),
    ):
        length_rows.extend(
            [metric, str(value), str(count)] for value, count in sorted(counts.items())
        )
    _write_tsv(output_dir / "distributions.tsv", ["metric", "value", "count"], length_rows)
    coverage_rows = (
        [reference, str(position), str(depth)]
        for reference, depths in result.coverage_by_reference.items()
        for position, depth in enumerate(depths, start=1)
    )
    _write_tsv(output_dir / "coverage.tsv", ["reference", "position", "depth"], coverage_rows)
