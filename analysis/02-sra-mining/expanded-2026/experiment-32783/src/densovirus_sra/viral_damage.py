"""Per-accession terminal damage summaries for EsViritu viral BAMs."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
import json
from pathlib import Path
from typing import Iterable, Mapping

from .authenticity import CANONICAL_BASES, COMPLEMENT, _aligned_pairs


TERMINAL_ENDS = ("5p", "3p")


def normalize_qname(name: str) -> str:
    """Normalize mate suffixes so read pairs count as one source template."""
    normalized = name.split(maxsplit=1)[0]
    if normalized.endswith(("/1", "/2")):
        normalized = normalized[:-2]
    return normalized


@dataclass
class EntityDamage:
    included_alignments: int = 0
    template_names: set[str] = field(default_factory=set)
    counts: Counter[tuple[str, int, str, str]] = field(default_factory=Counter)
    opportunities: Counter[tuple[str, int, str]] = field(default_factory=Counter)
    terminal_eligible: dict[str, int] = field(
        default_factory=lambda: {"5p": 0, "3p": 0}
    )

    @property
    def distinct_templates(self) -> int:
        return len(self.template_names)

    def merge(self, other: "EntityDamage") -> None:
        self.included_alignments += other.included_alignments
        self.template_names.update(other.template_names)
        self.counts.update(other.counts)
        self.opportunities.update(other.opportunities)
        for end in TERMINAL_ENDS:
            self.terminal_eligible[end] += other.terminal_eligible[end]


@dataclass
class ViralDamageSummary:
    accession_to_assembly: Mapping[str, str]
    layout: str
    screen: str
    min_mapq: int
    min_baseq: int
    terminal_positions: int
    record_counts: dict[str, int] = field(
        default_factory=lambda: {
            "total": 0,
            "included_primary": 0,
            "low_mapq": 0,
            "unmapped": 0,
            "secondary": 0,
            "supplementary": 0,
            "qc_failed": 0,
            "duplicate_flagged": 0,
        }
    )
    accessions: dict[str, EntityDamage] = field(default_factory=dict)

    def assembly_rollups(self) -> dict[str, EntityDamage]:
        result: dict[str, EntityDamage] = {}
        for accession, damage in self.accessions.items():
            assembly = self.accession_to_assembly[accession]
            result.setdefault(assembly, EntityDamage()).merge(damage)
        return result

    def as_dict(self) -> dict[str, object]:
        accessions = {
            accession: {
                "assembly": self.accession_to_assembly[accession],
                "included_alignments": damage.included_alignments,
                "distinct_templates": damage.distinct_templates,
                "terminal_eligible": damage.terminal_eligible,
            }
            for accession, damage in sorted(self.accessions.items())
        }
        assemblies = {
            assembly: {
                "included_alignments": damage.included_alignments,
                "distinct_templates": damage.distinct_templates,
                "terminal_eligible": damage.terminal_eligible,
            }
            for assembly, damage in sorted(self.assembly_rollups().items())
        }
        return {
            "screen": self.screen,
            "layout": self.layout,
            "filters": {
                "primary_alignments_only": True,
                "minimum_mapq": self.min_mapq,
                "minimum_baseq": self.min_baseq,
                "terminal_positions": self.terminal_positions,
                "exclude_secondary": True,
                "exclude_supplementary": True,
                "exclude_qc_failed": True,
                "exclude_duplicate_flagged": True,
                "exclude_clipped_physical_termini": True,
                "paired_end_physical_ends": "mate_5p_only",
            },
            "record_counts": self.record_counts,
            "accessions": accessions,
            "assemblies": assemblies,
        }


def _header_reference(line: str) -> str | None:
    if not line.startswith("@SQ\t"):
        return None
    for field in line.rstrip("\r\n").split("\t")[1:]:
        if field.startswith("SN:"):
            return field[3:]
    raise ValueError("SAM @SQ header lacks SN field")


def analyze_viral_sam(
    lines: Iterable[str],
    references: Mapping[str, str],
    accession_to_assembly: Mapping[str, str],
    *,
    layout: str,
    screen: str = "raw",
    min_mapq: int = 20,
    min_baseq: int = 20,
    terminal_positions: int = 10,
) -> ViralDamageSummary:
    """Stream SAM and retain only aggregate per-accession terminal evidence."""
    if layout not in {"SE", "PE"}:
        raise ValueError(f"unsupported layout: {layout}")
    if screen not in {"raw", "coordinate_deduplicated"}:
        raise ValueError(f"unsupported screen: {screen}")
    result = ViralDamageSummary(
        accession_to_assembly=accession_to_assembly,
        layout=layout,
        screen=screen,
        min_mapq=min_mapq,
        min_baseq=min_baseq,
        terminal_positions=terminal_positions,
    )
    for raw_line in lines:
        if not raw_line:
            continue
        if raw_line.startswith("@"):
            name = _header_reference(raw_line)
            if name is not None and name not in references:
                raise ValueError(f"SAM reference absent from FASTA: {name}")
            continue
        fields = raw_line.rstrip("\r\n").split("\t")
        if len(fields) < 11:
            raise ValueError("SAM alignment line has fewer than eleven fields")
        result.record_counts["total"] += 1
        qname, flag_text, accession, pos_text, mapq_text, cigar = fields[:6]
        flag = int(flag_text)
        exclusion_flags = (
            (0x4, "unmapped"),
            (0x100, "secondary"),
            (0x800, "supplementary"),
            (0x200, "qc_failed"),
            (0x400, "duplicate_flagged"),
        )
        excluded = False
        for bit, label in exclusion_flags:
            if flag & bit:
                result.record_counts[label] += 1
                excluded = True
                break
        if excluded:
            continue
        mapq = int(mapq_text)
        if mapq < min_mapq:
            result.record_counts["low_mapq"] += 1
            continue
        if accession not in references:
            raise ValueError(f"SAM reference absent from FASTA: {accession}")
        if accession not in accession_to_assembly:
            raise ValueError(f"SAM reference absent from metadata: {accession}")

        pairs, _soft_clipped, left_clipped, right_clipped = _aligned_pairs(
            int(pos_text), cigar, fields[9].upper(), fields[10], references[accession]
        )
        damage = result.accessions.setdefault(accession, EntityDamage())
        damage.included_alignments += 1
        damage.template_names.add(normalize_qname(qname))
        result.record_counts["included_primary"] += 1

        molecular_pairs = [(ref.upper(), read.upper(), quality) for _, ref, read, quality in pairs]
        if flag & 0x10:
            molecular_pairs = [
                (ref.translate(COMPLEMENT), read.translate(COMPLEMENT), quality)
                for ref, read, quality in reversed(molecular_pairs)
            ]
        clipped = {
            "5p": right_clipped if flag & 0x10 else left_clipped,
            "3p": left_clipped if flag & 0x10 else right_clipped,
        }
        eligible_ends = ("5p",) if layout == "PE" else TERMINAL_ENDS
        for end in eligible_ends:
            if clipped[end]:
                continue
            damage.terminal_eligible[end] += 1
            end_pairs = (
                molecular_pairs[:terminal_positions]
                if end == "5p"
                else list(reversed(molecular_pairs[-terminal_positions:]))
            )
            for position, (ref_base, read_base, quality) in enumerate(end_pairs, start=1):
                if ref_base not in CANONICAL_BASES or read_base not in CANONICAL_BASES:
                    continue
                if quality is None or quality < min_baseq:
                    continue
                damage.opportunities[(end, position, ref_base)] += 1
                damage.counts[(end, position, ref_base, read_base)] += 1
    return result


def _entity_rows(
    summary: ViralDamageSummary,
    entity_type: str,
    entities: Mapping[str, EntityDamage],
) -> Iterable[list[str]]:
    for entity_id, damage in sorted(entities.items()):
        for end in TERMINAL_ENDS:
            for position in range(1, summary.terminal_positions + 1):
                for ref_base in CANONICAL_BASES:
                    opportunities = damage.opportunities[(end, position, ref_base)]
                    for read_base in CANONICAL_BASES:
                        if read_base == ref_base:
                            continue
                        count = damage.counts[(end, position, ref_base, read_base)]
                        frequency = f"{count / opportunities:.8g}" if opportunities else "NA"
                        yield [
                            entity_type,
                            entity_id,
                            summary.screen,
                            end,
                            str(position),
                            ref_base,
                            read_base,
                            str(count),
                            str(opportunities),
                            frequency,
                        ]


def _write_tsv(path: Path, header: list[str], rows: Iterable[list[str]]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(row) + "\n")


def write_damage_outputs(summary: ViralDamageSummary, output_dir: Path) -> None:
    """Write compact per-accession and assembly-rollup damage outputs."""
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "summary.json").write_text(
        json.dumps(summary.as_dict(), indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    rows = list(_entity_rows(summary, "accession", summary.accessions))
    rows.extend(_entity_rows(summary, "assembly", summary.assembly_rollups()))
    _write_tsv(
        output_dir / "terminal-substitutions.tsv",
        [
            "entity_type",
            "entity_id",
            "screen",
            "end",
            "position",
            "reference_base",
            "read_base",
            "count",
            "opportunities",
            "frequency",
        ],
        rows,
    )
    accession_rows = []
    for accession, damage in sorted(summary.accessions.items()):
        accession_rows.append(
            [
                accession,
                summary.accession_to_assembly[accession],
                summary.screen,
                str(damage.included_alignments),
                str(damage.distinct_templates),
                str(damage.terminal_eligible["5p"]),
                str(damage.terminal_eligible["3p"]),
            ]
        )
    _write_tsv(
        output_dir / "accession-summary.tsv",
        [
            "accession",
            "assembly",
            "screen",
            "included_alignments",
            "distinct_templates",
            "eligible_5p_alignments",
            "eligible_3p_alignments",
        ],
        accession_rows,
    )
