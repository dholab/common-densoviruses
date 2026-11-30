from pathlib import Path

import pytest

from densovirus_sra.config import load_config


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def test_load_config_exposes_exact_scientific_constants() -> None:
    config = load_config(PROJECT_ROOT / "config" / "workflow.toml")

    assert config.thresholds.min_mapq == 20
    assert config.thresholds.min_aligned_bases == 200
    assert config.thresholds.expected_runs == 1_151
    assert config.reference_accessions == (
        "NC_076998",
        "PQ335166",
        "OQ835745.1",
        "MN968058",
        "MN687954.1",
    )
    assert config.staging_root == Path("/staging/groups/oconnor_group/32783")
    assert config.resources.cpus == 2
    assert config.resources.memory_gb_tiers == (4, 8, 16)
    assert config.max_materialize == 200


@pytest.mark.parametrize(
    "references,cpus",
    [
        (["NC_076998", "PQ335166", "OQ835745.1", "MN968058"], 2),
        (
            [
                "NC_076998",
                "PQ335166",
                "OQ835745.1",
                "MN968058",
                "MN687954.1",
            ],
            0,
        ),
    ],
)
def test_config_rejects_missing_reference_or_nonpositive_resource_values(
    tmp_path: Path, references: list[str], cpus: int
) -> None:
    quoted_references = ", ".join(f'"{value}"' for value in references)
    path = tmp_path / "workflow.toml"
    path.write_text(
        f"""
reference_accessions = [{quoted_references}]
staging_root = "/staging/groups/oconnor_group/32783"
max_materialize = 200

[thresholds]
min_mapq = 20
min_aligned_bases = 200
expected_runs = 1151

[resources]
cpus = {cpus}
memory_gb_tiers = [4, 8, 16]
disk_multiplier = 12
disk_overhead_gib = 10
disk_min_gib = 20
disk_max_gib = 2048
fallback_disk_gib = 100
fallback_memory_gb = 8
""".strip()
        + "\n"
    )

    with pytest.raises(ValueError):
        load_config(path)
