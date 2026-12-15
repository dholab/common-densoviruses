import csv
import hashlib
import json
from pathlib import Path

import pytest

from densovirus_sra.esviritu_campaign import render_esviritu_campaign


APPROVED_RUNS = ("ERR13760299", "ERR13760302")


def write_manifest(path: Path, runs: tuple[str, ...] = APPROVED_RUNS) -> None:
    rows = [
        {
            "run_accession": run,
            "layout": "SE",
            "cpus": "4",
            "memory_mb": "8192",
            "disk_kib": "31457280",
            "expected_bytes": "278000000" if run == "ERR13760299" else "379000000",
        }
        for run in runs
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def test_render_esviritu_campaign_is_exactly_two_staging_backed_dual_pass_jobs(
    tmp_path: Path,
) -> None:
    manifest = tmp_path / "manifest.tsv"
    run_dir = tmp_path / "campaign"
    write_manifest(manifest)
    staging = Path("/staging/groups/oconnor_group/32783/esviritu")

    summary = render_esviritu_campaign(
        manifest,
        run_dir,
        staging,
        staging / "container" / "esviritu-1.3.4.sif",
        staging / "db" / "v3.2.4",
        staging / "filter",
    )

    assert summary.total_runs == 2
    assert summary.queued_runs == 2
    queue_rows = [line.split("\t") for line in (run_dir / "queue.tsv").read_text().splitlines()]
    assert {row[0] for row in queue_rows} == set(APPROVED_RUNS)
    assert {tuple(row) for row in queue_rows} == {
        ("ERR13760299", "SE", "4", "8192", "31457280", "278000000"),
        ("ERR13760302", "SE", "4", "8192", "31457280", "379000000"),
    }

    submit = (run_dir / "map.sub").read_text()
    assert "max_materialize = 2" in submit
    assert "request_cpus = $(cpus)" in submit
    assert "request_memory = $(memory_mb)MB" in submit
    assert "request_disk = $(disk_kib)KB" in submit
    assert "Target.HasCHTCStaging" in submit
    assert "file:///staging/groups/oconnor_group/32783/esviritu/container/esviritu-1.3.4.sif" in submit
    assert "--min-align-length 70" in submit
    assert "--passes sensitivity,host_filtered" in submit
    assert "--database-dir /staging/groups/oconnor_group/32783/esviritu/db/v3.2.4" in submit
    assert "--filter-dir /staging/groups/oconnor_group/32783/esviritu/filter" in submit
    transfer_line = next(
        line for line in submit.splitlines() if line.startswith("transfer_input_files")
    )
    assert "/staging/" not in transfer_line
    assert "filter_seqs.fna" not in transfer_line

    metadata = json.loads((run_dir / "run_metadata.json").read_text())
    assert metadata["counts"] == {"queued": 2, "total": 2}
    assert metadata["runs"] == list(APPROVED_RUNS)
    assert metadata["passes"] == ["sensitivity", "host_filtered"]
    assert metadata["min_align_length"] == 70
    assert metadata["esviritu_version"] == "1.3.4"
    assert metadata["database_version"] == "v3.2.4"
    assert metadata["manifest_sha256"] == hashlib.sha256(manifest.read_bytes()).hexdigest()


@pytest.mark.parametrize(
    ("runs", "message"),
    [
        (("ERR13760299",), "exactly"),
        (("ERR13760299", "ERR13760299"), "duplicate"),
        (("ERR13760299", "SRR000001"), "not approved"),
        (("ERR13760299", "bad accession"), "invalid"),
    ],
)
def test_render_esviritu_campaign_rejects_scope_drift(
    tmp_path: Path, runs: tuple[str, ...], message: str
) -> None:
    manifest = tmp_path / "manifest.tsv"
    write_manifest(manifest, runs)
    staging = Path("/staging/groups/oconnor_group/32783/esviritu")

    with pytest.raises(ValueError, match=message):
        render_esviritu_campaign(
            manifest,
            tmp_path / "campaign",
            staging,
            staging / "container" / "esviritu-1.3.4.sif",
            staging / "db" / "v3.2.4",
            staging / "filter",
        )
