from __future__ import annotations

import json
import tarfile
import csv
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class RunSummary:
    run_accession: str
    source: str
    input_reads: int
    classified_reads: int
    unclassified_reads: int
    classified_fraction: float
    human_reads: int
    human_fraction: float
    viral_reads: int
    viral_fraction: float
    database_id: str
    method_id: str
    report_type: str
    archive: str


@dataclass(frozen=True)
class TaxonSummary:
    run_accession: str
    source: str
    rank_code: str
    taxid: str
    name: str
    clade_reads: int
    taxon_reads: int
    fraction_input: float
    fraction_classified: float
    is_viral: bool


def read_package(
    archive: Path, status_path: Path, *, source: str
) -> tuple[RunSummary, list[TaxonSummary]]:
    """Read the compact Bracken report from one already-validated package."""
    archive = Path(archive)
    status = json.loads(Path(status_path).read_text())
    accession = archive.name.split(".", 1)[0]
    if status.get("run_accession") != accession:
        raise ValueError("archive and status accession do not match")
    if status.get("state") != "complete":
        raise ValueError(f"status is not complete for {accession}")

    counts = status.get("counts", {})
    input_reads = int(counts["input"])
    classified = int(counts["classified"])
    unclassified = int(counts["unclassified"])
    if input_reads <= 0 or classified < 0 or unclassified < 0:
        raise ValueError(f"invalid read counts for {accession}")
    if classified + unclassified != input_reads:
        raise ValueError(f"read counts do not reconcile for {accession}")

    report_lines: list[str] | None = None
    with tarfile.open(archive, "r|gz") as tf:
        for member in tf:
            if not (
                member.isfile()
                and member.name.endswith("/classification.bracken.kreport")
            ):
                continue
            handle = tf.extractfile(member)
            if handle is None:
                raise ValueError(f"cannot read Bracken report for {accession}")
            report_lines = handle.read().decode("utf-8").splitlines()
            break
    if report_lines is None:
        raise ValueError(f"expected one Bracken report for {accession}")

    taxa: list[TaxonSummary] = []
    lineage_by_indent: dict[int, tuple[str, ...]] = {}
    human_reads = 0
    viral_reads = 0
    for line_number, line in enumerate(report_lines, start=1):
        fields = line.split("\t")
        if len(fields) != 6:
            raise ValueError(f"malformed report line {line_number} for {accession}")
        _, clade_text, taxon_text, rank_code, taxid, raw_name = fields
        clade_reads = int(clade_text)
        taxon_reads = int(taxon_text)
        indent = len(raw_name) - len(raw_name.lstrip(" "))
        parent_indents = [level for level in lineage_by_indent if level < indent]
        parent_lineage = lineage_by_indent[max(parent_indents)] if parent_indents else ()
        lineage = (*parent_lineage, taxid)
        lineage_by_indent = {
            level: taxids for level, taxids in lineage_by_indent.items() if level < indent
        }
        lineage_by_indent[indent] = lineage
        if taxid == "9606":
            human_reads = clade_reads
        if taxid == "10239":
            viral_reads = clade_reads
        taxa.append(
            TaxonSummary(
                run_accession=accession,
                source=source,
                rank_code=rank_code,
                taxid=taxid,
                name=raw_name.strip(),
                clade_reads=clade_reads,
                taxon_reads=taxon_reads,
                fraction_input=clade_reads / input_reads,
                fraction_classified=clade_reads / classified if classified else 0.0,
                is_viral="10239" in lineage,
            )
        )

    run = RunSummary(
        run_accession=accession,
        source=source,
        input_reads=input_reads,
        classified_reads=classified,
        unclassified_reads=unclassified,
        classified_fraction=classified / input_reads,
        human_reads=human_reads,
        human_fraction=human_reads / input_reads,
        viral_reads=viral_reads,
        viral_fraction=viral_reads / input_reads,
        database_id=str(status["database_id"]),
        method_id=str(status["method_id"]),
        report_type="bracken",
        archive=archive.name,
    )
    return run, taxa


def summarize_directories(
    sources: list[tuple[str, Path]],
    *,
    run_output: Path,
    taxon_output: Path,
    viral_output: Path,
) -> None:
    runs: list[RunSummary] = []
    taxa: list[TaxonSummary] = []
    seen: set[str] = set()
    for source_name, directory in sources:
        directory = Path(directory)
        for archive in sorted(directory.glob("*.kraken-package-v1.*.tar.gz")):
            accession = archive.name.split(".", 1)[0]
            if accession in seen:
                raise ValueError(f"duplicate run accession: {accession}")
            statuses = sorted(directory.glob(f"{accession}.*.kraken.status.json"))
            if len(statuses) != 1:
                raise ValueError(f"expected one status for {accession}")
            run, run_taxa = read_package(archive, statuses[0], source=source_name)
            runs.append(run)
            taxa.extend(run_taxa)
            seen.add(accession)

    if not runs:
        raise ValueError("no Kraken packages found")
    runs.sort(key=lambda row: row.run_accession)
    run_order = {row.run_accession: index for index, row in enumerate(runs)}
    taxa.sort(key=lambda row: run_order[row.run_accession])

    Path(run_output).parent.mkdir(parents=True, exist_ok=True)
    with Path(run_output).open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "run_accession",
                "source",
                "input_reads",
                "classified_reads",
                "unclassified_reads",
                "classified_fraction",
                "human_reads",
                "human_fraction",
                "viral_reads",
                "viral_fraction",
                "database_id",
                "method_id",
                "report_type",
                "archive",
            ]
        )
        for row in runs:
            writer.writerow(
                [
                    row.run_accession,
                    row.source,
                    row.input_reads,
                    row.classified_reads,
                    row.unclassified_reads,
                    f"{row.classified_fraction:.12g}",
                    row.human_reads,
                    f"{row.human_fraction:.12g}",
                    row.viral_reads,
                    f"{row.viral_fraction:.12g}",
                    row.database_id,
                    row.method_id,
                    row.report_type,
                    row.archive,
                ]
            )

    def write_taxa(output: Path, rows: list[TaxonSummary]) -> None:
        Path(output).parent.mkdir(parents=True, exist_ok=True)
        with Path(output).open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(
                [
                    "run_accession",
                    "source",
                    "rank_code",
                    "taxid",
                    "name",
                    "clade_reads",
                    "taxon_reads",
                    "fraction_input",
                    "fraction_classified",
                    "is_viral",
                ]
            )
            for row in rows:
                writer.writerow(
                    [
                        row.run_accession,
                        row.source,
                        row.rank_code,
                        row.taxid,
                        row.name,
                        row.clade_reads,
                        row.taxon_reads,
                        f"{row.fraction_input:.12g}",
                        f"{row.fraction_classified:.12g}",
                        "true" if row.is_viral else "false",
                    ]
                )

    write_taxa(Path(taxon_output), taxa)
    write_taxa(Path(viral_output), [row for row in taxa if row.is_viral])
