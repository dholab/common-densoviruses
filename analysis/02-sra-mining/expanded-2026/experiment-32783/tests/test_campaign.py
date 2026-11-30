import csv
import hashlib
import json
from pathlib import Path

from densovirus_sra.campaign import render_campaign, validated_completed_runs


def write_manifest(path: Path) -> None:
    rows = [
        {
            "run_accession": "SRR000001",
            "preset": "sr",
            "layout": "PE",
            "cpus": "2",
            "memory_mb": "4096",
            "disk_kib": "20971520",
            "expected_bytes": "1234",
            "preset_flag": "",
            "resource_flag": "",
        },
        {
            "run_accession": "ERR000002",
            "preset": "map-ont",
            "layout": "SE",
            "cpus": "2",
            "memory_mb": "8192",
            "disk_kib": "104857600",
            "expected_bytes": "5678",
            "preset_flag": "platform_fallback",
            "resource_flag": "size_fallback",
        },
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def publish_completed(staging: Path, run: str, reference_sha256: str) -> None:
    bam = staging / f"{run}.mapped.bam"
    bam.write_bytes(b"test bam")
    digest = hashlib.sha256(bam.read_bytes()).hexdigest()
    (staging / f"{run}.mapped.bam.bai").write_bytes(b"index")
    (staging / f"{run}.mapped.bam.sha256").write_text(
        f"{digest}  {run}.mapped.bam\n"
    )
    (staging / f"{run}.metrics.tsv").write_text(
        "run_accession\tdistinct_mapped_templates\talignment_records\t"
        "primary_alignments\tsecondary_alignments\tsupplementary_alignments\t"
        "unmapped_records\tmulti_reference_templates\ttemplates_by_reference\n"
        f"{run}\t1\t2\t1\t1\t0\t0\t1\tref_a:1;ref_b:1\n"
    )
    (staging / f"{run}.status.json").write_text(
        json.dumps(
            {
                "run_accession": run,
                "status": "success",
                "reference_sha256": reference_sha256,
                "bam_sha256": digest,
            }
        )
    )


def test_completed_runs_require_matching_status_reference_and_bam_checksum(
    tmp_path: Path,
) -> None:
    staging = tmp_path / "staging"
    staging.mkdir()
    publish_completed(staging, "SRR000001", "reference-digest")
    publish_completed(staging, "ERR000002", "stale-reference")

    assert validated_completed_runs(staging, "reference-digest") == {"SRR000001"}

    (staging / "SRR000001.mapped.bam").write_bytes(b"corrupt")
    assert validated_completed_runs(staging, "reference-digest") == set()


def test_render_campaign_has_capped_resource_aware_staging_only_queue(
    tmp_path: Path,
) -> None:
    manifest = tmp_path / "manifest.tsv"
    run_dir = tmp_path / "campaigns" / "production"
    write_manifest(manifest)

    summary = render_campaign(manifest, run_dir, 200, {"SRR000001"})

    assert summary.total_runs == 2
    assert summary.completed_runs == 1
    assert summary.queued_runs == 1
    submit = (run_dir / "map.sub").read_text()
    assert "universe = container" in submit
    assert (
        "container_image = file:///staging/groups/oconnor_group/32783/container/"
        "densovirus-sra-32783.sif" in submit
    )
    assert '+AccountingGroup = "Pathology_OConnor"' in submit
    assert "Target.HasCHTCStaging" in submit
    assert "request_cpus = $(cpus)" in submit
    assert "request_memory = $(memory_mb)MB" in submit
    assert "request_disk = $(disk_kib)KB" in submit
    assert '+PresetFlag = "$(preset_flag)"' in submit
    assert '+ResourceFlag = "$(resource_flag)"' in submit
    assert "max_materialize = 200" in submit
    assert "max_retries = 2" in submit
    assert "retry_until = 20" in submit
    assert "$(run_accession).$(Cluster).$(Process)" in submit
    assert 'transfer_output_files = ""' in submit
    assert ".bam" not in next(
        line for line in submit.splitlines() if line.startswith("transfer_input_files")
    )

    queue = (run_dir / "queue.tsv").read_text().splitlines()
    assert queue == [
        "ERR000002\tmap-ont\tSE\t2\t8192\t104857600\t5678\t"
        "platform_fallback\tsize_fallback"
    ]
    metadata = json.loads((run_dir / "run_metadata.json").read_text())
    assert metadata["manifest_sha256"] == hashlib.sha256(manifest.read_bytes()).hexdigest()
    assert metadata["counts"] == {"completed": 1, "queued": 1, "total": 2}


def test_completed_run_rejects_empty_index_and_malformed_metrics(tmp_path: Path) -> None:
    staging = tmp_path / "staging"
    staging.mkdir()
    publish_completed(staging, "SRR000001", "reference-digest")
    (staging / "SRR000001.mapped.bam.bai").write_bytes(b"")
    assert validated_completed_runs(staging, "reference-digest") == set()

    (staging / "SRR000001.mapped.bam.bai").write_bytes(b"index")
    (staging / "SRR000001.metrics.tsv").write_text("not\tvalid\n")
    assert validated_completed_runs(staging, "reference-digest") == set()
