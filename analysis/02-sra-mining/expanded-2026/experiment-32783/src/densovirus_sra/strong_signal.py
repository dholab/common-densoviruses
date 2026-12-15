"""Comparable forensic metrics for strong densovirus alignments."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from statistics import median
from typing import Iterable, Mapping

from densovirus_sra.authenticity import _aligned_pairs, _cigar_operations


@dataclass(frozen=True)
class AlignmentEvidence:
    qname: str
    reference: str
    start: int
    end: int
    strand: str
    cigar: str
    read_end: int
    aligned_sequence: str
    mapq: int
    base_qualities: tuple[tuple[int, str, int], ...]
    covered_positions: frozenset[int]
    base_calls: tuple[tuple[int, str], ...]

    @property
    def coordinate_signature(self) -> tuple[str, int, int, str]:
        """Alignment-end coordinates; a complete template key also joins its mate."""

        return (self.reference, self.start, self.end, self.strand)

    @property
    def fragment_signature(self) -> tuple[str, int, int, str, str, int, str]:
        return (
            self.reference,
            self.start,
            self.end,
            self.strand,
            self.cigar,
            self.read_end,
            self.aligned_sequence,
        )


@dataclass(frozen=True)
class TemplateEvidence:
    """One QNAME's qualifying primary ends; missing/filtered mates stay orphans."""

    qname: str
    records: tuple[AlignmentEvidence, ...]

    @property
    def references(self) -> frozenset[str]:
        return frozenset(record.reference for record in self.records)

    @property
    def coordinate_signature(self) -> tuple[tuple[str, int, int, str, int], ...]:
        # Both ends participate, including cross-reference mates. Do not infer
        # unobserved mate coordinates from RNEXT/PNEXT or merge orphan with pair.
        return tuple(sorted((*r.coordinate_signature, r.read_end) for r in self.records))

    @property
    def fragment_signature(self) -> tuple[tuple[str, int, int, str, str, int, str], ...]:
        return tuple(sorted(record.fragment_signature for record in self.records))

    @property
    def base_calls(self) -> dict[tuple[str, int], str]:
        """One vote per coordinate; highest quality wins, tied conflicts mask."""
        observations: dict[tuple[str, int], dict[str, int]] = defaultdict(dict)
        for record in self.records:
            for position, base, quality in record.base_qualities:
                alleles = observations[(record.reference, position)]
                alleles[base] = max(quality, alleles.get(base, -1))
        calls: dict[tuple[str, int], str] = {}
        for coordinate, alleles in observations.items():
            best = max(alleles.values())
            winners = [base for base, quality in alleles.items() if quality == best]
            if len(winners) == 1:
                calls[coordinate] = winners[0]
        return calls


def group_templates(alignments: Iterable[AlignmentEvidence]) -> list[TemplateEvidence]:
    """Join all qualifying ends by QNAME within one run, independent of order."""
    groups: dict[str, list[AlignmentEvidence]] = defaultdict(list)
    for record in alignments:
        groups[record.qname].append(record)
    return [
        TemplateEvidence(name, tuple(sorted(records, key=lambda r: r.fragment_signature)))
        for name, records in sorted(groups.items())
    ]


def deduplicate_templates(templates: Iterable[TemplateEvidence]) -> list[TemplateEvidence]:
    """Conservative UMI-free endpoint/orientation collapse of whole templates.

    Representative ranking: greatest summed passing aligned base quality across
    ends, then greatest summed MAPQ, then lexicographically smallest QNAME,
    then full sorted end signatures. No sequence participates in duplicate keys.
    Counts estimate coordinate-distinct molecules, not proven physical molecules.
    """
    def rank(template: TemplateEvidence) -> tuple:
        return (
            -sum(q for r in template.records for _p, _b, q in r.base_qualities),
            -sum(r.mapq for r in template.records),
            template.qname,
            template.fragment_signature,
        )

    representatives: dict[tuple, TemplateEvidence] = {}
    for template in templates:
        key = template.coordinate_signature
        if key not in representatives or rank(template) < rank(representatives[key]):
            representatives[key] = template
    return [representatives[key] for key in sorted(representatives)]


@dataclass(frozen=True)
class BreadthSummary:
    reference_length: int
    primary_alignments: int
    covered_bases: dict[int, int]
    mean_depth: float
    median_nonzero_depth: float
    maximum_depth: int


@dataclass(frozen=True)
class FragmentOverlap:
    shared: int
    sample_a: int
    sample_b: int


@dataclass(frozen=True)
class ConsensusDistance:
    callable_positions: int
    differences: int
    identity: float | None


def parse_sam_alignment(
    line: str,
    references: Mapping[str, str],
    *,
    minimum_mapq: int = 20,
    minimum_base_quality: int = 30,
) -> AlignmentEvidence | None:
    """Parse one qualifying primary SAM alignment into coordinate evidence."""

    if not line or line.startswith("@"):
        return None
    fields = line.rstrip("\r\n").split("\t")
    if len(fields) < 11:
        raise ValueError("SAM alignment line has fewer than eleven fields")
    flag = int(fields[1])
    mapq = int(fields[4])
    if flag & (0x4 | 0x100 | 0x800) or mapq < minimum_mapq:
        return None
    reference = fields[2]
    if reference not in references:
        raise ValueError(f"SAM reference absent from FASTA: {reference}")
    position = int(fields[3])
    cigar = fields[5]
    sequence = fields[9].upper()
    qualities = fields[10]
    pairs, _, _, _ = _aligned_pairs(
        position, cigar, sequence, qualities, references[reference]
    )
    base_calls = tuple(
        (coordinate + 1, read_base)
        for coordinate, _ref_base, read_base, quality in pairs
        if read_base in "ACGT"
        and quality is not None
        and quality >= minimum_base_quality
    )
    reference_consumed = sum(
        length for length, operation in _cigar_operations(cigar) if operation in "MDN=X"
    )
    read_end = 1 if flag & 0x40 else 2 if flag & 0x80 else 0
    return AlignmentEvidence(
        qname=fields[0],
        reference=reference,
        start=position,
        end=position + reference_consumed - 1,
        strand="-" if flag & 0x10 else "+",
        cigar=cigar,
        read_end=read_end,
        aligned_sequence=sequence,
        mapq=mapq,
        base_qualities=tuple(
            (coordinate + 1, base, quality)
            for coordinate, _ref_base, base, quality in pairs
            if base in "ACGT" and quality is not None and quality >= minimum_base_quality
        ),
        covered_positions=frozenset(position for position, _base in base_calls),
        base_calls=base_calls,
    )


def breadth_by_reference(
    alignments: Iterable[AlignmentEvidence],
    reference_lengths: Mapping[str, int],
    *,
    thresholds: tuple[int, ...] = (1, 3, 10),
) -> dict[str, BreadthSummary]:
    """Summarize base-quality-filtered depth and breadth for each reference."""

    depths = {name: [0] * length for name, length in reference_lengths.items()}
    counts: Counter[str] = Counter()
    for alignment in alignments:
        if alignment.reference not in depths:
            raise ValueError(f"unknown reference: {alignment.reference}")
        counts[alignment.reference] += 1
        for position, _base in alignment.base_calls:
            depths[alignment.reference][position - 1] += 1
    return _summarize_depths(depths, counts, thresholds)


def molecule_breadth_by_reference(
    templates: Iterable[TemplateEvidence],
    reference_lengths: Mapping[str, int],
    *,
    thresholds: tuple[int, ...] = (1, 3, 10),
) -> dict[str, BreadthSummary]:
    """Count one quality-resolved vote per template at an overlapping position."""
    depths = {name: [0] * length for name, length in reference_lengths.items()}
    counts: Counter[str] = Counter()
    for template in templates:
        counts.update(template.references)
        for (reference, position), _base in template.base_calls.items():
            depths[reference][position - 1] += 1
    return _summarize_depths(depths, counts, thresholds)


def _summarize_depths(
    depths: Mapping[str, list[int]], counts: Counter[str], thresholds: tuple[int, ...]
) -> dict[str, BreadthSummary]:
    result: dict[str, BreadthSummary] = {}
    for reference, values in depths.items():
        nonzero = [value for value in values if value]
        result[reference] = BreadthSummary(
            reference_length=len(values),
            primary_alignments=counts[reference],
            covered_bases={
                threshold: sum(value >= threshold for value in values)
                for threshold in thresholds
            },
            mean_depth=sum(values) / len(values) if values else 0.0,
            median_nonzero_depth=float(median(nonzero)) if nonzero else 0.0,
            maximum_depth=max(values, default=0),
        )
    return result


def prevalence_intervals(
    positions_by_run: Mapping[str, set[int] | frozenset[int]],
    *,
    minimum_runs: int,
) -> list[tuple[int, int]]:
    """Return disjoint inclusive intervals covered by at least N runs."""

    if minimum_runs < 1:
        raise ValueError("minimum_runs must be positive")
    prevalence: Counter[int] = Counter()
    for positions in positions_by_run.values():
        prevalence.update(positions)
    selected = sorted(position for position, count in prevalence.items() if count >= minimum_runs)
    if not selected:
        return []
    intervals: list[tuple[int, int]] = []
    start = previous = selected[0]
    for position in selected[1:]:
        if position != previous + 1:
            intervals.append((start, previous))
            start = position
        previous = position
    intervals.append((start, previous))
    return intervals


def exact_fragment_overlap(
    sample_a: Iterable[AlignmentEvidence], sample_b: Iterable[AlignmentEvidence]
) -> FragmentOverlap:
    signatures_a = {alignment.fragment_signature for alignment in sample_a}
    signatures_b = {alignment.fragment_signature for alignment in sample_b}
    return FragmentOverlap(
        shared=len(signatures_a & signatures_b),
        sample_a=len(signatures_a),
        sample_b=len(signatures_b),
    )


def consensus_calls(
    alignments: Iterable[AlignmentEvidence],
    *,
    minimum_depth: int = 3,
    minimum_fraction: float = 0.8,
) -> dict[tuple[str, int], str]:
    """Call consensus from deduplicated templates, counting overlapping mates once."""
    allele_counts: dict[tuple[str, int], Counter[str]] = defaultdict(Counter)
    for template in deduplicate_templates(group_templates(alignments)):
        for coordinate, base in template.base_calls.items():
            allele_counts[coordinate][base] += 1
    calls: dict[tuple[str, int], str] = {}
    for coordinate, counts in allele_counts.items():
        depth = sum(counts.values())
        allele, support = min(counts.items(), key=lambda item: (-item[1], item[0]))
        if depth >= minimum_depth and support / depth >= minimum_fraction:
            calls[coordinate] = allele
    return calls


def consensus_distance(
    calls_a: Mapping[tuple[str, int], str],
    calls_b: Mapping[tuple[str, int], str],
) -> ConsensusDistance:
    common = calls_a.keys() & calls_b.keys()
    differences = sum(calls_a[position] != calls_b[position] for position in common)
    callable_positions = len(common)
    return ConsensusDistance(
        callable_positions=callable_positions,
        differences=differences,
        identity=(1 - differences / callable_positions) if callable_positions else None,
    )
