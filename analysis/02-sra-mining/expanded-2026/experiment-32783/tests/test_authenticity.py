from __future__ import annotations

from densovirus_sra.authenticity import analyze_sam


REFERENCE = {"virus": "CAACCGGTTG"}


def sam_line(
    name: str,
    flag: int,
    pos: int,
    mapq: int,
    cigar: str,
    sequence: str,
    *tags: str,
) -> str:
    fields = [
        name,
        str(flag),
        "virus",
        str(pos),
        str(mapq),
        cigar,
        "*",
        "0",
        "0",
        sequence,
        "*",
        *tags,
    ]
    return "\t".join(fields) + "\n"


def terminal_count(result, end: str, position: int, ref: str, read: str) -> int:
    return result.terminal_counts.get((end, position, ref, read), 0)


def test_forward_terminal_damage_is_counted_in_molecular_orientation() -> None:
    # Reference CAACCGGTTG; terminal C>T at the molecule's 5-prime end and
    # terminal G>A at its 3-prime end.
    line = sam_line("forward", 0, 1, 60, "10M", "TAACCGGTTA", "NM:i:2")

    result = analyze_sam([line], REFERENCE, min_mapq=20, terminal_positions=2)

    assert result.included_alignments == 1
    assert terminal_count(result, "5p", 1, "C", "T") == 1
    assert terminal_count(result, "3p", 1, "G", "A") == 1


def test_reverse_alignment_is_normalized_to_molecular_orientation() -> None:
    # Reverse-strand SAM sequence is reference-oriented. Reversing and
    # complementing makes its molecular ends C>T at 5-prime and G>A at 3-prime.
    line = sam_line("reverse", 16, 1, 60, "10M", "TAACCGGTTA", "NM:i:2")

    result = analyze_sam([line], REFERENCE, min_mapq=20, terminal_positions=2)

    assert terminal_count(result, "5p", 1, "C", "T") == 1
    assert terminal_count(result, "3p", 1, "G", "A") == 1
    assert result.strand_counts == {"forward": 0, "reverse": 1}


def test_cigar_indels_and_soft_clips_do_not_shift_aligned_terminal_positions() -> None:
    # 2S + 3M + 1I + 2M + 1D + 4M consumes ten reference bases.
    line = sam_line("gapped", 0, 1, 50, "2S3M1I2M1D4M", "GGCAATCCGTTG", "NM:i:2")

    result = analyze_sam([line], REFERENCE, min_mapq=20, terminal_positions=2)

    assert result.included_alignments == 1
    assert result.soft_clipped_bases == 2
    assert result.aligned_length_counts == {9: 1}
    assert result.read_length_counts == {12: 1}
    assert result.coverage == [1, 1, 1, 1, 1, 0, 1, 1, 1, 1]


def test_filters_nonprimary_unmapped_and_low_mapq_records_but_counts_exclusions() -> None:
    records = [
        sam_line("good", 0, 1, 20, "10M", REFERENCE["virus"], "NM:i:0"),
        sam_line("low", 0, 1, 19, "10M", REFERENCE["virus"], "NM:i:0"),
        sam_line("secondary", 256, 1, 60, "10M", REFERENCE["virus"]),
        sam_line("supp", 2048, 1, 60, "10M", REFERENCE["virus"]),
        sam_line("unmapped", 4, 0, 0, "*", "A"),
    ]

    result = analyze_sam(records, REFERENCE, min_mapq=20)

    assert result.total_records == 5
    assert result.included_alignments == 1
    assert result.low_mapq_primary == 1
    assert result.secondary_alignments == 1
    assert result.supplementary_alignments == 1
    assert result.unmapped_records == 1


def test_ambiguous_bases_are_not_substitution_opportunities() -> None:
    reference = {"virus": "CNNG"}
    line = sam_line("ambiguous", 0, 1, 60, "4M", "TAAA")

    result = analyze_sam([line], reference, min_mapq=20, terminal_positions=4)
    rows = result.terminal_rows()

    five_prime_one = next(
        row for row in rows if row[0:4] == ["5p", "1", "C", "T"]
    )
    assert five_prime_one[4:7] == ["1", "1", "1"]
    assert not any(row[2] == "N" or row[3] == "N" for row in rows)


def test_zero_opportunity_frequency_is_reported_as_na() -> None:
    result = analyze_sam(
        [sam_line("no-c", 0, 1, 60, "4M", "AAAA")],
        {"virus": "AAAA"},
        terminal_positions=1,
    )

    row = next(row for row in result.terminal_rows() if row[0:4] == ["5p", "1", "C", "T"])
    assert row[5:7] == ["0", "NA"]


def test_terminal_rows_report_substitution_and_opportunity_base_quality() -> None:
    fields = sam_line("quality", 0, 1, 60, "10M", "TAACCGGTTA").rstrip().split("\t")
    fields[10] = "IIIIIIIIII"  # Phred 40

    result = analyze_sam(["\t".join(fields) + "\n"], REFERENCE, terminal_positions=1)
    row = next(row for row in result.terminal_rows() if row[0:4] == ["5p", "1", "C", "T"])

    assert row[7:] == ["40", "40"]


def test_soft_clipped_molecular_end_is_excluded_from_that_terminal_summary() -> None:
    records = [
        sam_line("left-clipped", 0, 1, 60, "1S9M", "ACAACCGGTT"),
        sam_line("right-clipped-reverse", 16, 1, 60, "9M1S", "CAACCGGTTG"),
    ]

    result = analyze_sam(records, REFERENCE, terminal_positions=1)

    assert result.terminal_eligible_alignments == {"5p": 0, "3p": 2}
    assert sum(
        count
        for (end, _position, _ref, _read), count in result.terminal_counts.items()
        if end == "5p"
    ) == 0


def test_read_name_multiplicity_is_summarized() -> None:
    records = [
        sam_line("duplicate", 0, 1, 60, "4M", "CAAC"),
        sam_line("duplicate", 0, 5, 60, "4M", "CGGT"),
        sam_line("unique", 0, 7, 60, "4M", "GTTG"),
    ]

    result = analyze_sam(records, REFERENCE)

    assert result.distinct_read_names == 2
    assert result.repeated_read_names == 1
    assert result.max_read_name_multiplicity == 2
