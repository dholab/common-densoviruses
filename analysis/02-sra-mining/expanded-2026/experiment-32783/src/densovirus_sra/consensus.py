"""Base-quality-aware consensus comparison for mapped densovirus reads."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import Iterable, Mapping

from densovirus_sra.authenticity import CANONICAL_BASES, _aligned_pairs


AlleleCounts = dict[str, list[Counter[str]]]


def count_sam_alleles(
    lines: Iterable[str],
    references: Mapping[str, str],
    *,
    min_mapq: int = 20,
    min_base_quality: int = 30,
) -> AlleleCounts:
    """Count canonical read bases by reference coordinate after quality filters."""

    counts: AlleleCounts = {
        name: [Counter() for _ in sequence] for name, sequence in references.items()
    }
    for raw_line in lines:
        if not raw_line or raw_line.startswith("@"):
            continue
        fields = raw_line.rstrip("\r\n").split("\t")
        if len(fields) < 11:
            raise ValueError("SAM alignment line has fewer than eleven fields")
        flag = int(fields[1])
        if flag & (0x4 | 0x100 | 0x800) or int(fields[4]) < min_mapq:
            continue
        reference_name = fields[2]
        if reference_name not in references:
            raise ValueError(f"SAM reference absent from FASTA: {reference_name}")
        pairs, _, _, _ = _aligned_pairs(
            int(fields[3]),
            fields[5],
            fields[9].upper(),
            fields[10],
            references[reference_name],
        )
        for coordinate, _ref_base, read_base, quality in pairs:
            if (
                read_base in CANONICAL_BASES
                and quality is not None
                and quality >= min_base_quality
            ):
                counts[reference_name][coordinate][read_base] += 1
    return counts


def _major_allele(counts: Counter[str]) -> tuple[str, int, int, float] | None:
    depth = sum(counts.values())
    if not depth:
        return None
    allele, support = min(counts.items(), key=lambda item: (-item[1], item[0]))
    return allele, support, depth, support / depth


@dataclass(frozen=True)
class ConsensusComparison:
    shared_covered_positions: int
    callable_positions: int
    identical_consensus_positions: int
    differences: list[dict[str, str | int | float]]
    callable_sites: list[dict[str, str | int | float]]


def compare_alleles(
    sample_a: AlleleCounts,
    sample_b: AlleleCounts,
    references: Mapping[str, str],
    *,
    min_depth: int = 3,
    min_consensus_fraction: float = 0.8,
) -> ConsensusComparison:
    """Compare high-confidence major alleles at jointly covered positions."""

    shared_covered = 0
    callable_sites: list[dict[str, str | int | float]] = []
    differences: list[dict[str, str | int | float]] = []
    for reference, sequence in references.items():
        if reference not in sample_a or reference not in sample_b:
            continue
        for coordinate, reference_base in enumerate(sequence):
            major_a = _major_allele(sample_a[reference][coordinate])
            major_b = _major_allele(sample_b[reference][coordinate])
            if major_a is None or major_b is None:
                continue
            shared_covered += 1
            allele_a, _support_a, depth_a, fraction_a = major_a
            allele_b, _support_b, depth_b, fraction_b = major_b
            if (
                depth_a < min_depth
                or depth_b < min_depth
                or fraction_a < min_consensus_fraction
                or fraction_b < min_consensus_fraction
            ):
                continue
            row: dict[str, str | int | float] = {
                "reference": reference,
                "position": coordinate + 1,
                "reference_base": reference_base,
                "sample_a_consensus": allele_a,
                "sample_a_depth": depth_a,
                "sample_a_fraction": fraction_a,
                "sample_b_consensus": allele_b,
                "sample_b_depth": depth_b,
                "sample_b_fraction": fraction_b,
            }
            callable_sites.append(row)
            if allele_a != allele_b:
                differences.append(row)
    return ConsensusComparison(
        shared_covered_positions=shared_covered,
        callable_positions=len(callable_sites),
        identical_consensus_positions=len(callable_sites) - len(differences),
        differences=differences,
        callable_sites=callable_sites,
    )
