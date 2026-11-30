"""Streaming summaries of mapped SAM records."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable


def normalize_template_name(qname: str) -> str:
    """Return a mate-independent template name without changing other suffixes."""

    if qname.endswith(("/1", "/2")):
        return qname[:-2]
    return qname


@dataclass(frozen=True)
class MappingMetrics:
    alignment_records: int
    unmapped_records: int
    primary_alignments: int
    secondary_alignments: int
    supplementary_alignments: int
    distinct_mapped_templates: int
    multi_reference_templates: int
    templates_by_reference: dict[str, int]

    @classmethod
    def header(cls) -> list[str]:
        return [
            "run_accession",
            "distinct_mapped_templates",
            "alignment_records",
            "primary_alignments",
            "secondary_alignments",
            "supplementary_alignments",
            "unmapped_records",
            "multi_reference_templates",
            "templates_by_reference",
        ]

    def to_tsv_rows(self, run_accession: str) -> list[list[str]]:
        per_reference = ";".join(
            f"{reference}:{count}"
            for reference, count in sorted(self.templates_by_reference.items())
        )
        values = [
            run_accession,
            str(self.distinct_mapped_templates),
            str(self.alignment_records),
            str(self.primary_alignments),
            str(self.secondary_alignments),
            str(self.supplementary_alignments),
            str(self.unmapped_records),
            str(self.multi_reference_templates),
            per_reference,
        ]
        return [self.header(), values]


def summarize_sam(lines: Iterable[str]) -> MappingMetrics:
    """Summarize SAM text while counting template support once per reference."""

    alignment_records = 0
    unmapped_records = 0
    primary_alignments = 0
    secondary_alignments = 0
    supplementary_alignments = 0
    template_references: dict[str, set[str]] = {}

    for raw_line in lines:
        if not raw_line or raw_line.startswith("@"):
            continue
        fields = raw_line.rstrip("\r\n").split("\t")
        if len(fields) < 3:
            raise ValueError("SAM alignment line has fewer than three fields")
        flag = int(fields[1])
        if flag & 0x4:
            unmapped_records += 1
            continue

        alignment_records += 1
        if flag & 0x100:
            secondary_alignments += 1
        elif flag & 0x800:
            supplementary_alignments += 1
        else:
            primary_alignments += 1

        template = normalize_template_name(fields[0])
        template_references.setdefault(template, set()).add(fields[2])

    templates_by_reference: dict[str, int] = {}
    for references in template_references.values():
        for reference in references:
            templates_by_reference[reference] = templates_by_reference.get(reference, 0) + 1

    return MappingMetrics(
        alignment_records=alignment_records,
        unmapped_records=unmapped_records,
        primary_alignments=primary_alignments,
        secondary_alignments=secondary_alignments,
        supplementary_alignments=supplementary_alignments,
        distinct_mapped_templates=len(template_references),
        multi_reference_templates=sum(
            len(references) > 1 for references in template_references.values()
        ),
        templates_by_reference=templates_by_reference,
    )
