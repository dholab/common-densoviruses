"""Typed workflow configuration with fail-closed validation."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import tomllib


@dataclass(frozen=True)
class ThresholdConfig:
    min_mapq: int
    min_aligned_bases: int
    expected_runs: int


@dataclass(frozen=True)
class ResourceConfig:
    cpus: int
    memory_gb_tiers: tuple[int, ...]
    disk_multiplier: int
    disk_overhead_gib: int
    disk_min_gib: int
    disk_max_gib: int
    fallback_disk_gib: int
    fallback_memory_gb: int


@dataclass(frozen=True)
class WorkflowConfig:
    thresholds: ThresholdConfig
    resources: ResourceConfig
    reference_accessions: tuple[str, ...]
    staging_root: Path
    max_materialize: int


def _positive_int(value: object, name: str) -> int:
    if not isinstance(value, int) or isinstance(value, bool) or value <= 0:
        raise ValueError(f"{name} must be a positive integer")
    return value


def load_config(path: Path) -> WorkflowConfig:
    """Load and validate a workflow TOML file."""
    with path.open("rb") as handle:
        raw = tomllib.load(handle)

    try:
        threshold_raw = raw["thresholds"]
        resource_raw = raw["resources"]
        references = tuple(raw["reference_accessions"])
        staging_root = Path(raw["staging_root"])
    except (KeyError, TypeError) as exc:
        raise ValueError(f"missing or invalid configuration field: {exc}") from exc

    if len(references) != 5 or len(set(references)) != 5:
        raise ValueError("reference_accessions must contain five unique values")
    if not all(isinstance(value, str) and value.strip() for value in references):
        raise ValueError("reference_accessions must contain nonempty strings")
    if not staging_root.is_absolute():
        raise ValueError("staging_root must be an absolute path")

    thresholds = ThresholdConfig(
        min_mapq=_positive_int(threshold_raw.get("min_mapq"), "thresholds.min_mapq"),
        min_aligned_bases=_positive_int(
            threshold_raw.get("min_aligned_bases"),
            "thresholds.min_aligned_bases",
        ),
        expected_runs=_positive_int(
            threshold_raw.get("expected_runs"), "thresholds.expected_runs"
        ),
    )

    memory_tiers_raw = resource_raw.get("memory_gb_tiers")
    if not isinstance(memory_tiers_raw, list) or not memory_tiers_raw:
        raise ValueError("resources.memory_gb_tiers must be a nonempty list")
    memory_tiers = tuple(
        _positive_int(value, "resources.memory_gb_tiers")
        for value in memory_tiers_raw
    )
    if memory_tiers != tuple(sorted(set(memory_tiers))):
        raise ValueError("resources.memory_gb_tiers must be unique and increasing")

    resources = ResourceConfig(
        cpus=_positive_int(resource_raw.get("cpus"), "resources.cpus"),
        memory_gb_tiers=memory_tiers,
        disk_multiplier=_positive_int(
            resource_raw.get("disk_multiplier"), "resources.disk_multiplier"
        ),
        disk_overhead_gib=_positive_int(
            resource_raw.get("disk_overhead_gib"), "resources.disk_overhead_gib"
        ),
        disk_min_gib=_positive_int(
            resource_raw.get("disk_min_gib"), "resources.disk_min_gib"
        ),
        disk_max_gib=_positive_int(
            resource_raw.get("disk_max_gib"), "resources.disk_max_gib"
        ),
        fallback_disk_gib=_positive_int(
            resource_raw.get("fallback_disk_gib"), "resources.fallback_disk_gib"
        ),
        fallback_memory_gb=_positive_int(
            resource_raw.get("fallback_memory_gb"),
            "resources.fallback_memory_gb",
        ),
    )
    if resources.disk_min_gib > resources.disk_max_gib:
        raise ValueError("resources.disk_min_gib cannot exceed disk_max_gib")
    if resources.fallback_memory_gb not in resources.memory_gb_tiers:
        raise ValueError("fallback memory must be one of memory_gb_tiers")

    return WorkflowConfig(
        thresholds=thresholds,
        resources=resources,
        reference_accessions=references,
        staging_root=staging_root,
        max_materialize=_positive_int(raw.get("max_materialize"), "max_materialize"),
    )
