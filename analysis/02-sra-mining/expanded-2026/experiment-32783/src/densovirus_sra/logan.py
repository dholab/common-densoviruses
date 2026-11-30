"""Parse Logan SAM alignments and select reproducible SRA run candidates."""

from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
from typing import Iterable, Iterator


CIGAR_OPERATION = re.compile(r"(\d+)([MIDNSHP=X])")
SRA_RUN = re.compile(r"^[SED]RR\d+$")


@dataclass(frozen=True)
class CigarLengths:
    aligned_bases: int
    query_span: int
    reference_span: int


@dataclass(frozen=True)
class AlignmentEvidence:
    run_accession: str
    qname: str
    flag: int
    reference: str
    position: int
    mapq: int
    cigar: str
    lengths: CigarLengths
    nm: int | None
    as_score: int | None


@dataclass(frozen=True)
class RunEvidence:
    run_accession: str
    references: tuple[str, ...]
    qualifying_alignment_count: int
    best_mapq: int
    max_aligned_bases: int


def parse_cigar(cigar: str) -> CigarLengths:
    """Return aligned/query/reference spans for one complete CIGAR string."""
    if not cigar or cigar == "*":
        raise ValueError("CIGAR is missing")
    operations = list(CIGAR_OPERATION.finditer(cigar))
    if not operations or "".join(match.group(0) for match in operations) != cigar:
        raise ValueError(f"malformed CIGAR: {cigar}")
    if any(int(match.group(1)) <= 0 for match in operations):
        raise ValueError(f"CIGAR operations must have positive length: {cigar}")

    aligned = query = reference = 0
    for match in operations:
        length = int(match.group(1))
        operation = match.group(2)
        if operation in {"M", "=", "X"}:
            aligned += length
        if operation in {"M", "I", "S", "=", "X"}:
            query += length
        if operation in {"M", "D", "N", "=", "X"}:
            reference += length
    return CigarLengths(aligned, query, reference)


def _optional_int(fields: list[str], tag: str) -> int | None:
    prefix = f"{tag}:i:"
    for field in fields:
        if field.startswith(prefix):
            try:
                return int(field[len(prefix) :])
            except ValueError as exc:
                raise ValueError(f"invalid integer tag {field}") from exc
    return None


def parse_record(line: str) -> AlignmentEvidence:
    """Parse one non-header SAM record."""
    fields = line.rstrip("\r\n").split("\t")
    if len(fields) < 11:
        raise ValueError("record has fewer than 11 SAM fields")
    qname = fields[0]
    run_accession = qname.split("_", 1)[0]
    if not SRA_RUN.fullmatch(run_accession):
        raise ValueError(f"QNAME does not begin with an SRA run accession: {qname}")
    try:
        flag = int(fields[1])
        position = int(fields[3])
        mapq = int(fields[4])
    except ValueError as exc:
        raise ValueError("FLAG, POS, and MAPQ must be integers") from exc
    if flag < 0 or position < 0 or not 0 <= mapq <= 255:
        raise ValueError("FLAG/POS/MAPQ values are outside SAM ranges")

    return AlignmentEvidence(
        run_accession=run_accession,
        qname=qname,
        flag=flag,
        reference=fields[2],
        position=position,
        mapq=mapq,
        cigar=fields[5],
        lengths=parse_cigar(fields[5]),
        nm=_optional_int(fields[11:], "NM"),
        as_score=_optional_int(fields[11:], "AS"),
    )


def select_runs(
    records: Iterable[AlignmentEvidence],
    min_mapq: int,
    min_aligned_bases: int,
) -> dict[str, RunEvidence]:
    """Select the union of runs with at least one qualifying alignment."""
    qualifying: dict[str, list[AlignmentEvidence]] = {}
    for record in records:
        if record.mapq >= min_mapq and record.lengths.aligned_bases >= min_aligned_bases:
            qualifying.setdefault(record.run_accession, []).append(record)

    selected: dict[str, RunEvidence] = {}
    for accession, alignments in sorted(qualifying.items()):
        selected[accession] = RunEvidence(
            run_accession=accession,
            references=tuple(sorted({record.reference for record in alignments})),
            qualifying_alignment_count=len(alignments),
            best_mapq=max(record.mapq for record in alignments),
            max_aligned_bases=max(record.lengths.aligned_bases for record in alignments),
        )
    return selected


def iter_sam(path: Path) -> Iterator[AlignmentEvidence]:
    """Stream parsed records from a plain or gzip-compressed SAM file."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("@"):
                continue
            try:
                yield parse_record(line)
            except ValueError as exc:
                raise ValueError(f"{path}:{line_number}: {exc}") from exc


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_evidence(
    sam_path: Path,
    metadata_dir: Path,
    provenance_path: Path,
    min_mapq: int,
    min_aligned_bases: int,
    expected_runs: int,
    expected_references: set[str] | None = None,
) -> dict[str, object]:
    """Parse a SAM file and write deterministic alignment/run evidence."""
    records = list(iter_sam(sam_path))
    records.sort(
        key=lambda row: (
            row.run_accession,
            row.reference,
            row.position,
            row.qname,
            row.cigar,
        )
    )
    selected = select_runs(records, min_mapq, min_aligned_bases)
    if len(selected) != expected_runs:
        raise ValueError(
            f"selected {len(selected):,} runs; expected {expected_runs:,}"
        )
    observed_references = {record.reference for record in records}
    if expected_references is not None and observed_references != expected_references:
        raise ValueError(
            "SAM reference set mismatch: expected "
            f"{sorted(expected_references)!r}, observed {sorted(observed_references)!r}"
        )

    metadata_dir.mkdir(parents=True, exist_ok=True)
    provenance_path.parent.mkdir(parents=True, exist_ok=True)
    alignment_fields = [
        "run_accession",
        "qname",
        "flag",
        "reference",
        "position",
        "mapq",
        "cigar",
        "aligned_bases",
        "query_span",
        "reference_span",
        "nm",
        "as_score",
    ]

    def alignment_row(record: AlignmentEvidence) -> dict[str, object]:
        return {
            "run_accession": record.run_accession,
            "qname": record.qname,
            "flag": record.flag,
            "reference": record.reference,
            "position": record.position,
            "mapq": record.mapq,
            "cigar": record.cigar,
            "aligned_bases": record.lengths.aligned_bases,
            "query_span": record.lengths.query_span,
            "reference_span": record.lengths.reference_span,
            "nm": "" if record.nm is None else record.nm,
            "as_score": "" if record.as_score is None else record.as_score,
        }

    all_path = metadata_dir / "logan-alignments.tsv"
    qualifying_path = metadata_dir / "logan-qualifying-alignments.tsv"
    for destination, rows in (
        (all_path, records),
        (
            qualifying_path,
            [
                record
                for record in records
                if record.mapq >= min_mapq
                and record.lengths.aligned_bases >= min_aligned_bases
            ],
        ),
    ):
        with destination.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=alignment_fields,
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(alignment_row(record) for record in rows)

    with (metadata_dir / "logan-runs.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        fields = [
            "run_accession",
            "references",
            "qualifying_alignment_count",
            "best_mapq",
            "max_aligned_bases",
        ]
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for evidence in selected.values():
            row = asdict(evidence)
            row["references"] = ",".join(evidence.references)
            writer.writerow(row)

    reference_counts = Counter(record.reference for record in records)
    summary: dict[str, object] = {
        "input_path": str(sam_path.resolve()),
        "input_bytes": sam_path.stat().st_size,
        "input_sha256": _sha256(sam_path),
        "min_mapq": min_mapq,
        "min_aligned_bases": min_aligned_bases,
        "record_count": len(records),
        "unique_run_count": len({record.run_accession for record in records}),
        "reference_counts": dict(sorted(reference_counts.items())),
        "reference_count": len(reference_counts),
        "selected_run_count": len(selected),
    }
    provenance_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    return summary
