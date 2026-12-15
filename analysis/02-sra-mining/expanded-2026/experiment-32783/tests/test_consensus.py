from __future__ import annotations

from densovirus_sra.consensus import compare_alleles, count_sam_alleles


REFERENCE = {"virus": "ACGT"}


def sam_line(name: str, sequence: str, quality: str, *, flag: int = 0, mapq: int = 60) -> str:
    return "\t".join(
        [name, str(flag), "virus", "1", str(mapq), "4M", "*", "0", "0", sequence, quality]
    ) + "\n"


def test_consensus_comparison_detects_a_supported_snp() -> None:
    sample_a = count_sam_alleles(
        [sam_line(f"a{i}", "ACGT", "IIII") for i in range(3)], REFERENCE
    )
    sample_b = count_sam_alleles(
        [sam_line(f"b{i}", "ATGT", "IIII") for i in range(3)], REFERENCE
    )

    comparison = compare_alleles(sample_a, sample_b, REFERENCE, min_depth=3)

    assert comparison.shared_covered_positions == 4
    assert comparison.callable_positions == 4
    assert comparison.identical_consensus_positions == 3
    assert comparison.differences == [
        {
            "reference": "virus",
            "position": 2,
            "reference_base": "C",
            "sample_a_consensus": "C",
            "sample_a_depth": 3,
            "sample_a_fraction": 1.0,
            "sample_b_consensus": "T",
            "sample_b_depth": 3,
            "sample_b_fraction": 1.0,
        }
    ]


def test_allele_counter_excludes_low_quality_low_mapq_and_nonprimary_bases() -> None:
    lines = [
        sam_line("kept", "ACGT", "IIII"),
        sam_line("low-base-quality", "ATGT", "I!II"),
        sam_line("low-mapq", "ATGT", "IIII", mapq=19),
        sam_line("secondary", "ATGT", "IIII", flag=256),
        sam_line("supplementary", "ATGT", "IIII", flag=2048),
    ]

    counts = count_sam_alleles(lines, REFERENCE, min_mapq=20, min_base_quality=30)

    assert counts["virus"][1] == {"C": 1}


def test_ambiguous_consensus_is_not_called_as_a_difference() -> None:
    sample_a = count_sam_alleles(
        [sam_line(f"a{i}", "ACGT", "IIII") for i in range(5)], REFERENCE
    )
    sample_b = count_sam_alleles(
        [
            sam_line("b1", "ACGT", "IIII"),
            sam_line("b2", "ACGT", "IIII"),
            sam_line("b3", "ATGT", "IIII"),
            sam_line("b4", "ATGT", "IIII"),
        ],
        REFERENCE,
    )

    comparison = compare_alleles(
        sample_a, sample_b, REFERENCE, min_depth=3, min_consensus_fraction=0.8
    )

    assert comparison.shared_covered_positions == 4
    assert comparison.callable_positions == 3
    assert comparison.differences == []
