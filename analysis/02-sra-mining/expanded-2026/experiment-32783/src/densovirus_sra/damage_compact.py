from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path


def _log_comb(n: int, k: int) -> float:
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def _fisher_greater(a: int, n_terminal: int, c: int, n_background: int) -> float:
    changes = a + c
    maximum = min(n_terminal, changes)
    minimum = max(0, changes - n_background)
    if a > maximum or a < minimum:
        return float("nan")
    denominator = _log_comb(n_terminal + n_background, changes)
    return min(
        1.0,
        math.fsum(
            math.exp(
                _log_comb(n_terminal, x)
                + _log_comb(n_background, changes - x)
                - denominator
            )
            for x in range(a, maximum + 1)
        ),
    )


def _format_rate(numerator: int, denominator: int) -> str:
    return f"{numerator / denominator:.12g}" if denominator else "NA"


def _format_enrichment(
    terminal_changes: int,
    terminal_opportunities: int,
    background_changes: int,
    background_opportunities: int,
) -> str:
    if not terminal_opportunities or not background_opportunities:
        return "NA"
    terminal_rate = terminal_changes / terminal_opportunities
    background_rate = background_changes / background_opportunities
    if background_rate == 0:
        return "inf" if terminal_rate else "NA"
    return f"{terminal_rate / background_rate:.12g}"


def summarize_canonical_damage(
    damage_path: Path,
    density_path: Path,
    by_run_path: Path,
    by_virus_path: Path,
) -> dict[str, int]:
    name_sets: dict[str, set[str]] = defaultdict(set)
    with Path(density_path).open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name_sets[row["Accession"]].add(row["Name"])
    names = {
        accession: " | ".join(sorted(accession_names))
        for accession, accession_names in name_sets.items()
    }

    # Values are terminal changes/opportunities then background changes/opportunities.
    by_run: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0, 0, 0])
    with Path(damage_path).open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if (
                row["pass"] != "host_filtered"
                or row["entity_type"] != "accession"
                or row["screen"] != "coordinate_deduplicated"
            ):
                continue
            canonical = (row["end"], row["reference_base"], row["read_base"])
            if canonical not in {("5p", "C", "T"), ("3p", "G", "A")}:
                continue
            position = int(row["position"])
            if position < 1 or position > 5:
                continue
            values = by_run[(row["run_accession"], row["entity_id"])]
            offset = 0 if position == 1 else 2
            values[offset] += int(row["count"])
            values[offset + 1] += int(row["opportunities"])

    by_run = {key: value for key, value in by_run.items() if value[1] or value[3]}
    aggregates: dict[str, list[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])
    run_header = [
        "run_accession",
        "accession",
        "name",
        "terminal_changes",
        "terminal_opportunities",
        "background_changes_positions_2_5",
        "background_opportunities_positions_2_5",
        "terminal_rate",
        "background_rate_positions_2_5",
        "terminal_to_background_enrichment",
        "fisher_greater_p",
    ]
    Path(by_run_path).parent.mkdir(parents=True, exist_ok=True)
    with Path(by_run_path).open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(run_header)
        for (run, accession), values in sorted(by_run.items()):
            terminal_changes, terminal_opportunities, background_changes, background_opportunities = values
            name = names.get(accession, "unknown")
            p_value = _fisher_greater(
                terminal_changes,
                terminal_opportunities,
                background_changes,
                background_opportunities,
            )
            writer.writerow(
                [
                    run,
                    accession,
                    name,
                    terminal_changes,
                    terminal_opportunities,
                    background_changes,
                    background_opportunities,
                    _format_rate(terminal_changes, terminal_opportunities),
                    _format_rate(background_changes, background_opportunities),
                    _format_enrichment(*values),
                    f"{p_value:.12g}",
                ]
            )
            aggregate = aggregates[accession]
            aggregate[0] += 1
            for index, value in enumerate(values, start=1):
                aggregate[index] += value

    virus_header = [
        "accession",
        "name",
        "runs_with_opportunity",
        "terminal_changes",
        "terminal_opportunities",
        "background_changes_positions_2_5",
        "background_opportunities_positions_2_5",
        "terminal_rate",
        "background_rate_positions_2_5",
        "terminal_to_background_enrichment",
        "fisher_greater_p",
    ]
    Path(by_virus_path).parent.mkdir(parents=True, exist_ok=True)
    with Path(by_virus_path).open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(virus_header)
        for accession, aggregate in sorted(aggregates.items()):
            run_count, terminal_changes, terminal_opportunities, background_changes, background_opportunities = aggregate
            values = [terminal_changes, terminal_opportunities, background_changes, background_opportunities]
            p_value = _fisher_greater(
                terminal_changes,
                terminal_opportunities,
                background_changes,
                background_opportunities,
            )
            writer.writerow(
                [
                    accession,
                    names.get(accession, "unknown"),
                    run_count,
                    *values,
                    _format_rate(terminal_changes, terminal_opportunities),
                    _format_rate(background_changes, background_opportunities),
                    _format_enrichment(*values),
                    f"{p_value:.12g}",
                ]
            )
    return {"runs": len(by_run), "viruses": len(aggregates)}
