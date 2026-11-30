from __future__ import annotations

import json
from pathlib import Path
import subprocess

import pytest

from densovirus_sra.viral_damage import analyze_viral_sam, normalize_qname, write_damage_outputs


REFERENCES = {"ACC1.1": "CAACCGGTTG", "ACC2.1": "CAACCGGTTG"}
ASSEMBLIES = {"ACC1.1": "ASM1", "ACC2.1": "ASM1"}


def sam_line(
    name: str,
    flag: int = 0,
    reference: str = "ACC1.1",
    pos: int = 1,
    mapq: int = 60,
    cigar: str = "10M",
    sequence: str = "TAACCGGTTA",
    quality: str = "IIIIIIIIII",
) -> str:
    return "\t".join(
        [
            name,
            str(flag),
            reference,
            str(pos),
            str(mapq),
            cigar,
            "*",
            "0",
            "0",
            sequence,
            quality,
        ]
    ) + "\n"


def count(summary, accession: str, end: str, position: int, ref: str, read: str) -> int:
    return summary.accessions[accession].counts[(end, position, ref, read)]


def test_forward_reverse_accessions_and_assembly_rollup() -> None:
    lines = [
        "@SQ\tSN:ACC1.1\tLN:10\n",
        "@SQ\tSN:ACC2.1\tLN:10\n",
        sam_line("forward", reference="ACC1.1"),
        sam_line("reverse", flag=16, reference="ACC2.1"),
    ]

    summary = analyze_viral_sam(lines, REFERENCES, ASSEMBLIES, layout="SE")

    assert count(summary, "ACC1.1", "5p", 1, "C", "T") == 1
    assert count(summary, "ACC2.1", "5p", 1, "C", "T") == 1
    assembly = summary.assembly_rollups()["ASM1"]
    assert assembly.counts[("5p", 1, "C", "T")] == 2
    assert assembly.opportunities[("5p", 1, "C")] == 2


def test_filters_mapq_baseq_and_disallowed_flags() -> None:
    low_quality = list("IIIIIIIIII")
    low_quality[0] = "4"  # Phred 19
    lines = [
        sam_line("good"),
        sam_line("low-mapq", mapq=19),
        sam_line("low-baseq", quality="".join(low_quality)),
        sam_line("secondary", flag=0x100),
        sam_line("supplementary", flag=0x800),
        sam_line("qc-failed", flag=0x200),
        sam_line("duplicate", flag=0x400),
        sam_line("unmapped", flag=0x4, reference="*", pos=0, mapq=0, cigar="*", sequence="A", quality="I"),
    ]

    summary = analyze_viral_sam(lines, REFERENCES, ASSEMBLIES, layout="SE")

    assert summary.record_counts == {
        "total": 8,
        "included_primary": 2,
        "low_mapq": 1,
        "unmapped": 1,
        "secondary": 1,
        "supplementary": 1,
        "qc_failed": 1,
        "duplicate_flagged": 1,
    }
    assert count(summary, "ACC1.1", "5p", 1, "C", "T") == 1
    assert summary.accessions["ACC1.1"].opportunities[("5p", 1, "C")] == 1


def test_clipped_physical_termini_and_paired_mates() -> None:
    clipped = sam_line(
        "single-clipped", cigar="1S9M", sequence="ATAACCGGTT", quality="IIIIIIIIII"
    )
    single = analyze_viral_sam([clipped], REFERENCES, ASSEMBLIES, layout="SE")
    assert single.accessions["ACC1.1"].terminal_eligible == {"5p": 0, "3p": 1}

    paired = analyze_viral_sam(
        [sam_line("pair/1", flag=0x41), sam_line("pair/2", flag=0x91)],
        REFERENCES,
        ASSEMBLIES,
        layout="PE",
    )
    assert paired.accessions["ACC1.1"].terminal_eligible == {"5p": 2, "3p": 0}
    assert paired.accessions["ACC1.1"].distinct_templates == 1


def test_qname_normalization_and_zero_opportunities(tmp_path: Path) -> None:
    assert normalize_qname("instrument:1/1") == "instrument:1"
    assert normalize_qname("instrument:1/2 extra") == "instrument:1"
    summary = analyze_viral_sam(
        [sam_line("read", sequence="AAAA", cigar="4M", quality="IIII")],
        {"ACC1.1": "AAAA"},
        {"ACC1.1": "ASM1"},
        layout="SE",
        screen="raw",
    )
    write_damage_outputs(summary, tmp_path)

    terminal = (tmp_path / "terminal-substitutions.tsv").read_text()
    assert "accession\tACC1.1\traw\t5p\t1\tC\tT\t0\t0\tNA" in terminal
    payload = json.loads((tmp_path / "summary.json").read_text())
    assert payload["filters"]["minimum_baseq"] == 20
    assert payload["filters"]["exclude_clipped_physical_termini"] is True


def test_rejects_bam_header_reference_absent_from_fasta() -> None:
    with pytest.raises(ValueError, match="absent from FASTA"):
        analyze_viral_sam(
            ["@SQ\tSN:MISSING.1\tLN:10\n"], REFERENCES, ASSEMBLIES, layout="SE"
        )


def test_real_samtools_duplicate_removal_changes_terminal_count(tmp_path: Path) -> None:
    sam = tmp_path / "fixture.sam"
    sam.write_text(
        "@HD\tVN:1.6\tSO:unsorted\n"
        "@SQ\tSN:ACC1.1\tLN:10\n"
        + sam_line("duplicate-a", flag=0, sequence="TAACCGGTTA")
        + sam_line("duplicate-b", flag=0, sequence="TAACCGGTTA"),
        encoding="utf-8",
    )
    raw_bam = tmp_path / "raw.bam"
    namesort = tmp_path / "namesort.bam"
    fixmate = tmp_path / "fixmate.bam"
    coordsort = tmp_path / "coordsort.bam"
    dedup = tmp_path / "dedup.bam"
    subprocess.run(["samtools", "view", "-b", "-o", raw_bam, sam], check=True)
    subprocess.run(["samtools", "sort", "-n", "-o", namesort, raw_bam], check=True)
    subprocess.run(["samtools", "fixmate", "-m", namesort, fixmate], check=True)
    subprocess.run(["samtools", "sort", "-o", coordsort, fixmate], check=True)
    subprocess.run(["samtools", "markdup", "-r", coordsort, dedup], check=True)

    def analyze(path: Path):
        completed = subprocess.run(
            ["samtools", "view", "-h", path], check=True, text=True, capture_output=True
        )
        return analyze_viral_sam(
            completed.stdout.splitlines(keepends=True), REFERENCES, ASSEMBLIES, layout="SE"
        )

    assert count(analyze(raw_bam), "ACC1.1", "5p", 1, "C", "T") == 2
    assert count(analyze(dedup), "ACC1.1", "5p", 1, "C", "T") == 1
