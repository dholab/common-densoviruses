from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

import pytest

from densovirus_sra import strong_signal

from densovirus_sra.strong_signal import (
    breadth_by_reference,
    consensus_calls,
    consensus_distance,
    exact_fragment_overlap,
    parse_sam_alignment,
    prevalence_intervals,
)


REFERENCES = {"ref": "AACCGGTTAACC"}


def sam_line(
    name: str,
    *,
    flag: int = 0,
    position: int = 1,
    cigar: str = "3M",
    sequence: str = "AAC",
    quality: str | None = None,
    mapq: int = 60,
) -> str:
    quality = quality or "I" * len(sequence)
    return (
        f"{name}\t{flag}\tref\t{position}\t{mapq}\t{cigar}\t*\t0\t0\t"
        f"{sequence}\t{quality}"
    )


def test_parse_alignment_uses_cigar_aware_reference_coordinates() -> None:
    # Catches treating soft clips/insertions as reference coverage or deletions
    # as observed bases.
    evidence = parse_sam_alignment(
        sam_line(
            "complex",
            position=3,
            cigar="2S3M1I2M1D2M",
            sequence="TTAACCGGTT",
        ),
        REFERENCES,
    )

    assert evidence is not None
    assert evidence.start == 3
    assert evidence.end == 10
    assert evidence.covered_positions == frozenset({3, 4, 5, 6, 7, 9, 10})


def test_parse_alignment_preserves_alignment_oriented_sequence() -> None:
    # Catches strand loss and orientation-dependent exact-fragment matching.
    forward = parse_sam_alignment(
        sam_line("forward", flag=0, cigar="6M", sequence="AACCGG"), REFERENCES
    )
    reverse = parse_sam_alignment(
        sam_line("reverse", flag=16, cigar="6M", sequence="CCGGTT"), REFERENCES
    )

    assert forward is not None and reverse is not None
    assert forward.strand == "+"
    assert reverse.strand == "-"
    assert forward.aligned_sequence == "AACCGG"
    assert reverse.aligned_sequence == "CCGGTT"


def test_breadth_counts_depth_thresholds_independently() -> None:
    # Catches reporting any-depth breadth as supported breadth at 3x/10x.
    records = [
        parse_sam_alignment(sam_line("a", position=1), REFERENCES),
        parse_sam_alignment(sam_line("b", position=2), REFERENCES),
    ]
    summary = breadth_by_reference(
        [record for record in records if record is not None], {"ref": 10}
    )["ref"]

    assert summary.covered_bases == {1: 4, 3: 0, 10: 0}
    assert summary.mean_depth == pytest.approx(0.6)
    assert summary.median_nonzero_depth == pytest.approx(1.5)
    assert summary.maximum_depth == 2


def test_coordinate_signature_collapses_names_but_preserves_orientation() -> None:
    # Catches treating every PCR copy as a molecule or merging opposite-strand
    # fragments that happen to have the same endpoints.
    a = parse_sam_alignment(sam_line("a"), REFERENCES)
    b = parse_sam_alignment(sam_line("b"), REFERENCES)
    reverse = parse_sam_alignment(sam_line("reverse", flag=16), REFERENCES)

    assert a is not None and b is not None and reverse is not None
    assert a.coordinate_signature == b.coordinate_signature
    assert a.coordinate_signature != reverse.coordinate_signature


def test_prevalence_intervals_preserve_disjoint_shared_blocks() -> None:
    # Catches collapsing separated shared regions into one misleading span.
    positions = {
        "a": {1, 2, 3, 8},
        "b": {2, 3, 4, 8},
        "c": {3, 8, 9},
    }

    assert prevalence_intervals(positions, minimum_runs=2) == [(2, 3), (8, 8)]
    assert prevalence_intervals(positions, minimum_runs=3) == [(3, 3), (8, 8)]


def test_exact_fragment_overlap_requires_coordinate_cigar_sequence_and_read_end() -> None:
    # Catches calling fragments shared from coordinate overlap alone.
    a = [parse_sam_alignment(sam_line("a", flag=64), REFERENCES)]
    b = [parse_sam_alignment(sam_line("b", flag=64), REFERENCES)]
    different_sequence = [
        parse_sam_alignment(
            sam_line("c", flag=64, sequence="AAT"), REFERENCES
        )
    ]
    different_read_end = [
        parse_sam_alignment(sam_line("d", flag=128), REFERENCES)
    ]

    assert exact_fragment_overlap(
        [x for x in a if x], [x for x in b if x]
    ).shared == 1
    assert exact_fragment_overlap(
        [x for x in a if x], [x for x in different_sequence if x]
    ).shared == 0
    assert exact_fragment_overlap(
        [x for x in a if x], [x for x in different_read_end if x]
    ).shared == 0


def test_exact_fragment_overlap_preserves_alignment_orientation() -> None:
    # Catches calling opposite-strand alignments the same physical fragment
    # merely because their stored sequences are reverse complements.
    forward = parse_sam_alignment(
        sam_line("forward", flag=64, cigar="6M", sequence="AACCGG"), REFERENCES
    )
    reverse = parse_sam_alignment(
        sam_line("reverse", flag=80, cigar="6M", sequence="CCGGTT"), REFERENCES
    )

    assert forward is not None and reverse is not None
    assert exact_fragment_overlap([forward], [reverse]).shared == 0


def test_consensus_distance_uses_only_jointly_callable_positions() -> None:
    # Catches counting uncovered or low-support positions as identity/difference.
    sample_a = [
        parse_sam_alignment(sam_line(f"a{i}", position=i + 1, sequence="AAAAA"[:5-i], cigar=f"{5-i}M"), REFERENCES)
        for i in range(3)
    ]
    sample_b = [
        parse_sam_alignment(sam_line(f"b{i}", position=i + 1, sequence="AATAA"[i:], cigar=f"{5-i}M"), REFERENCES)
        for i in range(3)
    ]
    calls_a = consensus_calls([x for x in sample_a if x])
    calls_b = consensus_calls([x for x in sample_b if x])

    distance = consensus_distance(calls_a, calls_b)
    assert distance.callable_positions == 3
    assert distance.differences == 1
    assert distance.identity == pytest.approx(2 / 3)


@pytest.mark.parametrize("cutoffs", [(20, 30, 3, 0.8), (25, 35, 2, 0.9)])
def test_cli_writes_all_four_deterministic_evidence_tables(tmp_path: Path, cutoffs: tuple) -> None:
    # Catches a CLI that computes metrics but omits the cohort overlap,
    # fragment-sharing, or divergence evidence needed for interpretation.
    reference = tmp_path / "reference.fasta"
    reference.write_text(">ref\nAACCGGTTAACC\n")
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "sra_accession\tbiosample\tbioproject\torganism\t"
        "distinct_mapped_templates\tbam_path\n"
        "RUN_A\tSAMPLE_A\tPROJECT_X\tHomo sapiens\t3\t/a.bam\n"
        "RUN_B\tSAMPLE_B\tPROJECT_X\tMus musculus\t3\t/b.bam\n"
    )
    fake_samtools = tmp_path / "samtools"
    fake_samtools.write_text(
        "#!/bin/sh\n"
        "printf '@SQ\\tSN:ref\\tLN:12\\n'\n"
        "case \"$3\" in\n"
        "  /a.bam) seq=AAC ;;\n"
        "  /b.bam) seq=ATC ;;\n"
        "  *) exit 2 ;;\n"
        "esac\n"
        "for n in 1 2 3; do "
        "printf 'r%s\\t0\\tref\\t1\\t60\\t3M\\t*\\t0\\t0\\t%s\\tIII\\n' \"$n\" \"$seq\"; "
        "done\n"
    )
    fake_samtools.chmod(0o755)
    output = tmp_path / "out"

    subprocess.run(
        [
            sys.executable,
            "scripts/summarize_strong_densovirus_signals.py",
            "--metadata",
            str(metadata),
            "--reference",
            str(reference),
            "--samtools",
            str(fake_samtools),
            "--output-dir",
            str(output),
            "--shared-project",
            "PROJECT_X",
            "--fragment-pair",
            "RUN_A:RUN_B",
            "--minimum-mapq", str(cutoffs[0]),
            "--minimum-base-quality", str(cutoffs[1]),
            "--consensus-minimum-depth", str(cutoffs[2]),
            "--consensus-minimum-fraction", str(cutoffs[3]),
        ],
        check=True,
    )

    expected = {
        "existing-bam-metrics.tsv",
        "shared-coverage.tsv",
        "exact-fragment-sharing.tsv",
        "consensus-divergence.tsv",
    }
    assert {path.name for path in output.iterdir()} == expected
    with (output / "existing-bam-metrics.tsv").open(newline="") as handle:
        metrics = list(csv.DictReader(handle, delimiter="\t"))
    assert [(row["run_accession"], row["breadth_3x_bases"]) for row in metrics] == [
        ("RUN_A", "3"),
        ("RUN_B", "3"),
    ]
    assert [row["coordinate_molecules"] for row in metrics] == ["1", "1"]
    assert [row["dedup_breadth_3x_bases"] for row in metrics] == ["0", "0"]
    with (output / "shared-coverage.tsv").open(newline="") as handle:
        shared = list(csv.DictReader(handle, delimiter="\t"))
    assert any(row["minimum_runs"] == "2" and row["intervals"] == "1-3" for row in shared)
    with (output / "exact-fragment-sharing.tsv").open(newline="") as handle:
        overlap = list(csv.DictReader(handle, delimiter="\t"))
    assert overlap[0]["shared_fragments"] == "0"
    with (output / "consensus-divergence.tsv").open(newline="") as handle:
        distances = list(csv.DictReader(handle, delimiter="\t"))
    pair = next(row for row in distances if row["sample_b"] == "RUN_B")
    assert pair["callable_positions"] == "0"
    assert pair["differences"] == "0"
    for path in output.iterdir():
        with path.open(newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        for row in rows:
            assert row["minimum_mapq"] == str(cutoffs[0])
            assert row["minimum_base_quality"] == str(cutoffs[1])
            assert row["consensus_minimum_depth"] == str(cutoffs[2])
            assert row["consensus_minimum_fraction"] == str(cutoffs[3])
            assert row["deduplication_method"] == "template_endpoints_orientation_v1"
            assert row["consensus_deduplicated"] == "true"
            assert row["depth_unit"]
            assert row["deduplication_status"]



def evidence(*lines: str):
    return [record for line in lines if (record := parse_sam_alignment(line, REFERENCES))]


def test_pcr_copies_cannot_make_consensus_callable() -> None:
    # PCR copies at one endpoint provide one molecule, never depth three.
    records = evidence(*(sam_line(f"copy{i}", sequence="AAA") for i in range(20)))
    assert consensus_calls(records) == {}


def test_exact_sharing_does_not_conflate_same_strand_reverse_complements() -> None:
    assert exact_fragment_overlap(
        evidence(sam_line("a", sequence="AAA")),
        evidence(sam_line("b", sequence="TTT")),
    ).shared == 0


def test_template_metrics_join_mates_and_keep_distinct_mate_endpoints() -> None:
    # Two templates share read 1 but have different read 2 endpoints. A PCR
    # copy of the first pair collapses as a whole pair, never as two molecules.
    records = evidence(
        sam_line("pair_a", flag=65),
        sam_line("pair_a", flag=145, position=3, sequence="CAA"),
        sam_line("copy_a", flag=65),
        sam_line("copy_a", flag=145, position=3, sequence="CAA"),
        sam_line("pair_b", flag=65),
        sam_line("pair_b", flag=145, position=4),
    )
    templates = strong_signal.group_templates(records)
    assert len(templates) == 3
    molecules = strong_signal.deduplicate_templates(templates)
    assert len(molecules) == 2
    summary = strong_signal.molecule_breadth_by_reference(molecules, {"ref": 12})["ref"]
    assert summary.covered_bases == {1: 6, 3: 0, 10: 0}
    assert summary.maximum_depth == 2
    assert summary.mean_depth == pytest.approx(11 / 12)


def test_overlapping_mates_vote_once_and_quality_resolves_conflict() -> None:
    records = evidence(
        sam_line("pair", flag=65, sequence="AAA", quality="III"),
        sam_line("pair", flag=145, position=3, sequence="CCC", quality="HHH"),
    )
    assert consensus_calls(records, minimum_depth=1) == {
        ("ref", 1): "A", ("ref", 2): "A", ("ref", 3): "A",
        ("ref", 4): "C", ("ref", 5): "C",
    }
    assert consensus_calls(records, minimum_depth=2) == {}


def test_equal_quality_disagreeing_mates_are_uncallable() -> None:
    records = evidence(
        sam_line("pair", flag=65, sequence="AAA"),
        sam_line("pair", flag=145, position=3, sequence="CCC"),
    )
    assert ("ref", 3) not in consensus_calls(records, minimum_depth=1)


@pytest.mark.parametrize("criterion", ["base_quality", "mapq", "qname"])
def test_duplicate_representative_is_quality_ranked_and_order_invariant(criterion: str) -> None:
    kwargs = {
        "base_quality": ({"quality": "HHH"}, {"quality": "III"}),
        "mapq": ({"mapq": 30}, {"mapq": 60}),
        "qname": ({}, {}),
    }
    low, high = kwargs[criterion]
    records = evidence(sam_line("z", sequence="CCC", **low), sam_line("a", sequence="AAA", **high))
    for ordered in [records, list(reversed(records))]:
        molecules = strong_signal.deduplicate_templates(strong_signal.group_templates(ordered))
        assert [m.qname for m in molecules] == ["a"]
        assert consensus_calls(ordered, minimum_depth=1) == {
            ("ref", 1): "A", ("ref", 2): "A", ("ref", 3): "A",
        }



def test_pcr_allele_does_not_overrule_three_independent_templates() -> None:
    # Ten C copies at one endpoint plus three independent A templates: molecule
    # support is 3/4 A, below 0.8; raw reads would incorrectly call C at 0.75.
    records = evidence(
        *(sam_line(f"copy{i}", sequence="CCC") for i in range(10)),
        sam_line("independent_1", flag=16, sequence="AAA"),
        sam_line("independent_2", position=2, cigar="2M", sequence="AA"),
        sam_line("independent_3", position=3, cigar="1M", sequence="A"),
    )
    assert consensus_calls(records, minimum_fraction=0.75) == {("ref", 3): "A"}


def test_filtered_mate_stays_an_orphan_and_is_not_merged_with_complete_pair() -> None:
    records = evidence(
        sam_line("orphan", flag=65),
        sam_line("orphan", flag=145, position=4, mapq=19),
        sam_line("complete", flag=65),
        sam_line("complete", flag=145, position=4),
    )
    molecules = strong_signal.deduplicate_templates(strong_signal.group_templates(records))
    assert len(molecules) == 2
    assert sorted(len(m.records) for m in molecules) == [1, 2]
