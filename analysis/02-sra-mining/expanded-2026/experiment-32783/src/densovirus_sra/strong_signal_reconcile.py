"""Fail-closed reconciliation for the strong-densovirus follow-up campaign."""

from __future__ import annotations

import csv
import json
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable

from .strong_signal_archive import validate_result


FOCAL_REFERENCES = {
    "NC_076998", "NC_076998.1", "PQ335166", "PQ335166.1", "OQ835745", "OQ835745.1",
    "MN968058", "MN968058.1", "MN687954", "MN687954.1",
}
MANIFEST_FIELDS = (
    "run_accession", "biosample", "biosample_group", "bioproject", "material", "role",
    "selection_scope", "source_reference_circularity",
)
REQUIRED_MANIFEST_FIELDS = set(MANIFEST_FIELDS)


class ReconciliationError(ValueError):
    """The frozen experimental scope is internally inconsistent."""


def _blank_existing_evidence() -> dict[str, object]:
    return {
        "shared_fragments_with_negative_control": 0,
        "max_fraction_shared_with_negative_control": 0.0,
        "negative_control_partners": "",
        "negative_control_consensus_callable": 0,
        "negative_control_consensus_identity": "",
    }


@dataclass(frozen=True)
class Reconciliation:
    run_rows: list[dict[str, object]]
    biosample_rows: list[dict[str, object]]
    project_rows: list[dict[str, object]]
    interpretation_rows: list[dict[str, object]]


def _read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or not REQUIRED_MANIFEST_FIELDS.issubset(reader.fieldnames):
            missing = sorted(REQUIRED_MANIFEST_FIELDS - set(reader.fieldnames or ()))
            raise ReconciliationError(f"manifest missing required fields: {', '.join(missing)}")
        rows = list(reader)
    seen: dict[str, tuple[str, str]] = {}
    for row in rows:
        run = row["run_accession"]
        if not run:
            raise ReconciliationError("manifest contains empty run accession")
        identity = (row["biosample_group"], row["bioproject"])
        if run in seen:
            raise ReconciliationError(f"duplicate run in manifest: {run}")
        seen[run] = identity
    return sorted(rows, key=lambda row: row["run_accession"])


def _number(value: object, cast: Callable = int) -> object:
    if value in (None, ""):
        return ""
    return cast(value)


def _best_focal_coverage(path: Path) -> dict[str, object]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["reference_id"] in FOCAL_REFERENCES]
    if not rows:
        raise ReconciliationError("coverage table has no focal references")
    best = max(rows, key=lambda row: (float(row["breadth_1x"]), float(row["mean_depth"]), row["reference_id"]))
    return {
        "best_reference": best["reference_id"],
        "best_breadth_1x": float(best["breadth_1x"]),
        "best_breadth_3x": float(best["breadth_3x"]),
        "best_breadth_10x": float(best["breadth_10x"]),
        "best_mean_depth": float(best["mean_depth"]),
        "best_callable_positions": int(best["callable_positions"]),
        "best_divergent_positions": int(best["divergent_positions"]),
        "best_divergence": _number(best["divergence"], float),
    }


def _blank_metrics() -> dict[str, object]:
    fields = (
        "total_input_templates", "mapped_templates", "viral_candidate_templates",
        "deduplicated_viral_candidate_templates", "focal_templates", "competitor_templates",
        "mammal_marker_templates", "arthropod_marker_templates", "adapter_templates",
        "best_reference", "best_breadth_1x", "best_breadth_3x", "best_breadth_10x",
        "best_mean_depth", "best_callable_positions", "best_divergent_positions", "best_divergence",
        "assembly_status", "contig_count", "bounded_scope",
        "shared_fragments_with_negative_control", "max_fraction_shared_with_negative_control",
        "negative_control_partners", "negative_control_consensus_callable",
        "negative_control_consensus_identity",
    )
    return dict.fromkeys(fields, "")


def _validated_row(manifest: dict[str, str], directory: Path) -> dict[str, object]:
    method = json.loads((directory / "method.json").read_text())
    embedded = method.get("row", {})
    for field in ("run_accession", "biosample_group", "bioproject"):
        if embedded.get(field) != manifest[field]:
            raise ReconciliationError(f"validated transaction disagrees with manifest field {field}")
    metrics = json.loads((directory / "metrics.json").read_text())
    contamination = json.loads((directory / "contamination.json").read_text())
    assembly = json.loads((directory / "assembly.json").read_text())
    markers = metrics.get("marker_template_counts", {})
    return {
        "total_input_templates": int(metrics["total_input_templates"]),
        "mapped_templates": int(metrics["mapped_templates"]),
        "viral_candidate_templates": int(metrics["viral_candidate_templates"]),
        "deduplicated_viral_candidate_templates": int(metrics["deduplicated_viral_candidate_templates"]),
        "focal_templates": int(markers.get("focal", 0)),
        "competitor_templates": int(markers.get("densovirus_competitor", 0)),
        "mammal_marker_templates": int(markers.get("mammal_marker", 0)),
        "arthropod_marker_templates": int(markers.get("arthropod_marker", 0)),
        "adapter_templates": int(markers.get("adapter", 0)),
        **_best_focal_coverage(directory / "coverage.tsv"),
        "assembly_status": assembly["status"],
        "contig_count": int(assembly["contig_count"]),
        "bounded_scope": contamination["scope"],
    }


def interpret_run(row: dict[str, object]) -> dict[str, str]:
    """Assign a conservative evidence label; never infer infection from mapping."""
    boundary = "Sequence association only; host infection is not established."
    if row.get("result_state") != "validated":
        label = "unresolved"
        rationale = "No independently validated result is available."
    else:
        role = str(row.get("role", ""))
        circularity = str(row.get("source_reference_circularity", ""))
        focal = int(row.get("focal_templates") or 0)
        dedup = int(row.get("deduplicated_viral_candidate_templates") or 0)
        breadth1 = float(row.get("best_breadth_1x") or 0)
        breadth3 = float(row.get("best_breadth_3x") or 0)
        blank_shared = int(row.get("shared_fragments_with_negative_control") or 0)
        blank_callable = int(row.get("negative_control_consensus_callable") or 0)
        blank_identity = float(row.get("negative_control_consensus_identity") or 0)
        if role == "negative_control" and focal:
            label = "negative_control_background"
            rationale = "Densovirus support in an explicit blank/background control limits biological attribution."
        elif role in {"source_reference_control", "reference_source_control"} or circularity.startswith("reference_source"):
            label = "source_reference_control_not_independent"
            rationale = "This run contributed the reference or is otherwise circular and is not independent confirmation."
        elif role == "shared_region_control" and focal:
            label = "shared_region_pattern_requires_batch_explanation"
            rationale = "A recurrent restricted-coordinate signal requires assay, reagent, and batch explanations before biology."
        elif blank_shared > 0 or (blank_callable >= 200 and blank_identity >= 0.995):
            label = "negative_control_linked_sequence_background"
            rationale = "Exact fragments or a near-identical callable consensus link this signal to a negative control."
        elif focal == 0:
            label = "no_competitive_densovirus_signal"
            rationale = "No focal-reference templates survived competitive assignment."
        elif dedup >= 10 and breadth1 >= 0.5 and breadth3 >= 0.2:
            label = "host_associated_sequence_candidate"
            rationale = "Broad support from multiple deduplicated templates merits follow-up, while sample type and controls remain decisive."
        else:
            label = "low_or_narrow_support_sequence_signal"
            rationale = "Support is too sparse or localized for a genome-scale host-association candidate."
    return {"interpretation": label, "rationale": rationale, "claim_boundary": boundary}


def _biosample_rows(run_rows: list[dict[str, object]]) -> list[dict[str, object]]:
    grouped: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in run_rows:
        grouped[str(row["biosample_group"])].append(row)
    output = []
    for group, rows in sorted(grouped.items()):
        valid = [row for row in rows if row["result_state"] == "validated"]
        projects = sorted({str(row["bioproject"]) for row in rows})
        output.append({
            "biosample_group": group,
            "biosamples": ";".join(sorted({str(row["biosample"]) for row in rows})),
            "bioprojects": ";".join(projects),
            "roles": ";".join(sorted({str(row["role"]) for row in rows})),
            "planned_run_count": len(rows),
            "validated_run_count": len(valid),
            "unresolved_run_count": len(rows) - len(valid),
            "biological_unit_count": 1,
            "max_focal_templates": max((int(row["focal_templates"]) for row in valid), default=""),
            "max_best_breadth_1x": max((float(row["best_breadth_1x"]) for row in valid), default=""),
            "run_interpretations": ";".join(sorted({str(row["interpretation"]) for row in rows})),
            "claim_boundary": "One BioSample-level association unit; technical runs are not independent hosts.",
        })
    return output


def _project_rows(run_rows: list[dict[str, object]], denominator_rows: list[dict[str, str]] | None,
                  shared_coordinates: dict[str, dict[str, object]]) -> list[dict[str, object]]:
    selected: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in run_rows:
        selected[str(row["bioproject"])].append(row)
    denominators: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in denominator_rows or []:
        denominators[row["bioproject"]].append(row)
    output = []
    for project in sorted(set(selected) | set(denominators)):
        rows = selected.get(project, [])
        valid = [row for row in rows if row["result_state"] == "validated"]
        output.append({
            "bioproject": project,
            "project_denominator_run_count": len(denominators[project]) if project in denominators else "",
            "denominator_status": "complete_manifest" if project in denominators else "not_frozen_for_project",
            "selected_run_count": len(rows),
            "validated_run_count": len(valid),
            "validated_biosample_count": len({str(row["biosample_group"]) for row in valid}),
            "biosamples_with_focal_signal": len({str(row["biosample_group"]) for row in valid if int(row["focal_templates"]) > 0}),
            "negative_control_runs_with_signal": sum(row["role"] == "negative_control" and int(row["focal_templates"]) > 0 for row in valid),
            "shared_coordinate_reference": shared_coordinates.get(project, {}).get("reference", ""),
            "shared_coordinate_minimum_runs": shared_coordinates.get(project, {}).get("minimum_runs", ""),
            "shared_coordinate_covered_bases": shared_coordinates.get(project, {}).get("covered_bases", ""),
            "shared_coordinate_intervals": shared_coordinates.get(project, {}).get("intervals", ""),
            "claim_boundary": "Selected runs are not a prevalence estimate unless the complete project denominator was analyzed.",
        })
    return output


def _read_optional_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _existing_evidence(evidence_dir: Path | None, manifest: list[dict[str, str]]):
    per_run: dict[str, dict[str, object]] = defaultdict(lambda: {
        "shared_fragments_with_negative_control": 0,
        "max_fraction_shared_with_negative_control": 0.0,
        "negative_control_partners": set(),
        "negative_control_consensus_callable": 0,
        "negative_control_consensus_identity": "",
    })
    shared_coordinates: dict[str, dict[str, object]] = {}
    if evidence_dir is None:
        return per_run, shared_coordinates
    negative = {row["run_accession"] for row in manifest if row["role"] == "negative_control"}
    for row in _read_optional_tsv(evidence_dir / "exact-fragment-sharing.tsv"):
        if row.get("reference") not in FOCAL_REFERENCES:
            continue
        a, b = row.get("sample_a", ""), row.get("sample_b", "")
        for run, partner, fraction_field in ((a, b, "fraction_of_a_shared"), (b, a, "fraction_of_b_shared")):
            if partner not in negative or run in negative:
                continue
            shared = int(row.get("shared_fragments") or 0)
            fraction = row.get(fraction_field, "")
            fraction_value = 0.0 if fraction in ("", "NA") else float(fraction)
            per_run[run]["shared_fragments_with_negative_control"] = max(
                int(per_run[run]["shared_fragments_with_negative_control"]), shared
            )
            per_run[run]["max_fraction_shared_with_negative_control"] = max(
                float(per_run[run]["max_fraction_shared_with_negative_control"]), fraction_value
            )
            if shared:
                per_run[run]["negative_control_partners"].add(partner)
    for row in _read_optional_tsv(evidence_dir / "consensus-divergence.tsv"):
        if row.get("comparison") != "sample_pair" or row.get("reference") not in FOCAL_REFERENCES:
            continue
        a, b = row.get("sample_a", ""), row.get("sample_b", "")
        for run, partner in ((a, b), (b, a)):
            if partner not in negative or run in negative or row.get("identity") in ("", "NA"):
                continue
            callable_positions = int(row.get("callable_positions") or 0)
            if callable_positions >= int(per_run[run]["negative_control_consensus_callable"]):
                per_run[run]["negative_control_consensus_callable"] = callable_positions
                per_run[run]["negative_control_consensus_identity"] = float(row["identity"])
                per_run[run]["negative_control_partners"].add(partner)
    for row in _read_optional_tsv(evidence_dir / "shared-coverage.tsv"):
        covered = int(row.get("covered_bases") or 0)
        if not covered or row.get("reference") not in FOCAL_REFERENCES:
            continue
        project = row["bioproject"]
        candidate = {
            "reference": row["reference"], "minimum_runs": int(row["minimum_runs"]),
            "covered_bases": covered, "intervals": row["intervals"],
        }
        prior = shared_coordinates.get(project)
        if prior is None or (candidate["minimum_runs"], candidate["covered_bases"]) > (prior["minimum_runs"], prior["covered_bases"]):
            shared_coordinates[project] = candidate
    for evidence in per_run.values():
        evidence["negative_control_partners"] = ";".join(sorted(evidence["negative_control_partners"]))
    return per_run, shared_coordinates


def reconcile(
    manifest_path: Path,
    project_manifest_path: Path | None,
    results_root: Path,
    *,
    validator: Callable[[Path, str], object] = validate_result,
    evidence_dir: Path | None = None,
) -> Reconciliation:
    manifest = _read_manifest(manifest_path)
    denominators = _read_manifest(project_manifest_path) if project_manifest_path else None
    run_evidence, shared_coordinates = _existing_evidence(evidence_dir, manifest)
    run_rows: list[dict[str, object]] = []
    for source in manifest:
        directory = results_root / source["run_accession"]
        row: dict[str, object] = {key: source[key] for key in MANIFEST_FIELDS}
        if not directory.is_dir():
            row.update(result_state="missing", validation_detail="result directory absent", status="", **_blank_metrics())
        else:
            try:
                status = validator(directory, source["run_accession"])
                outcome = status.get("status", "") if isinstance(status, dict) else ""
                if outcome not in {"success", "no_hits"}:
                    raise ReconciliationError(f"non-success terminal outcome: {outcome}")
                row.update(result_state="validated", validation_detail="validated", status=outcome)
                row.update(_validated_row(source, directory))
            except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as error:
                row.update(result_state="invalid", validation_detail=f"{type(error).__name__}: {error}", status="", **_blank_metrics())
        if row["result_state"] == "validated":
            evidence = run_evidence.get(source["run_accession"], _blank_existing_evidence())
            row.update(evidence)
        row.update(interpret_run(row))
        run_rows.append(row)
    run_rows.sort(key=lambda row: str(row["run_accession"]))
    interpretation_rows = [{
        "run_accession": row["run_accession"], "biosample_group": row["biosample_group"],
        "bioproject": row["bioproject"], "role": row["role"], "result_state": row["result_state"],
        "interpretation": row["interpretation"], "rationale": row["rationale"],
        "claim_boundary": row["claim_boundary"],
    } for row in run_rows]
    return Reconciliation(run_rows, _biosample_rows(run_rows),
                          _project_rows(run_rows, denominators, shared_coordinates), interpretation_rows)


def write_tsv(path: Path, rows: Iterable[dict[str, object]]) -> None:
    rows = list(rows)
    if not rows:
        raise ReconciliationError(f"refusing to write empty table: {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_reconciliation(output_dir: Path, result: Reconciliation) -> None:
    write_tsv(output_dir / "run-summary.tsv", result.run_rows)
    write_tsv(output_dir / "biosample-summary.tsv", result.biosample_rows)
    write_tsv(output_dir / "project-summary.tsv", result.project_rows)
    write_tsv(output_dir / "candidate-interpretation.tsv", result.interpretation_rows)


def render_report(result: Reconciliation, *, expected_run_count: int | None = None) -> str:
    validated = [row for row in result.run_rows if row["result_state"] == "validated"]
    total = expected_run_count if expected_run_count is not None else len(result.run_rows)
    provisional = len(validated) < total
    labels = Counter(str(row["interpretation"]) for row in result.run_rows)
    lines = [
        "# Strong densovirus follow-up reconciliation",
        "",
        f"**Status: {'PROVISIONAL' if provisional else 'COMPLETE'}** — {len(validated)} of {total} planned runs have independently validated results.",
        "",
        "This report treats BioSamples as biological units and runs as technical observations. Mapping demonstrates sequence association; it does not establish infection, replication, or the sampled organism as the viral host.",
        "",
        "## Evidence labels",
        "",
    ]
    for label, count in sorted(labels.items()):
        lines.append(f"- `{label}`: {count} run(s)")
    lines += [
        "",
        "## Interpretation boundaries",
        "",
        "Negative controls, source-reference circularity, restricted shared-coordinate patterns, bounded marker evidence, breadth, molecule support, and sequence divergence must be considered together. Project-level fractions are not prevalence estimates unless every run in the frozen denominator was analyzed.",
        "",
    ]
    return "\n".join(lines)
