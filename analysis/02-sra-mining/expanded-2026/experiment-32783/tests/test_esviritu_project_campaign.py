import hashlib
import json
from pathlib import Path

from densovirus_sra.esviritu_project_campaign import (
    FILTER_SHA256,
    IMAGE_SHA256,
    PANGENOME_SHA256,
    render_project_campaign,
    select_project_smoke_runs,
)
from densovirus_sra.esviritu_lge_archive import ArchiveValidationError


PROJECT_ROOT = Path(__file__).resolve().parents[1]
MANIFEST = PROJECT_ROOT / "manifests" / "prjeb76548-runs.tsv"


def _write_sidecar(path: Path, digest: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("fixture\n", encoding="utf-8")
    Path(f"{path}.sha256").write_text(f"{digest}  {path.name}\n", encoding="utf-8")


def _assets(tmp_path: Path) -> tuple[Path, Path, Path, Path]:
    staging = tmp_path / "staging"
    image = staging / "container" / "esviritu-1.3.4.sif"
    database = staging / "db" / "v3.2.4"
    pangenome = database / "virus_pathogen_database.fna"
    filter_fasta = staging / "filter" / "filter_seqs.fna"
    _write_sidecar(image, IMAGE_SHA256)
    pangenome.parent.mkdir(parents=True, exist_ok=True)
    pangenome.write_text("fixture\n", encoding="utf-8")
    (database / "asset.sha256").write_text(
        f"{PANGENOME_SHA256}  virus_pathogen_database.fna\n", encoding="utf-8"
    )
    _write_sidecar(filter_fasta, FILTER_SHA256)
    return staging, image, database, filter_fasta.parent


def test_project_renderer_pins_scope_resources_assets_and_staging(tmp_path: Path) -> None:
    staging, image, database, filter_dir = _assets(tmp_path)
    run_dir = tmp_path / "campaign"

    summary = render_project_campaign(
        MANIFEST,
        run_dir,
        staging,
        image,
        database,
        filter_dir,
        results_root=staging / "project" / "results",
    )

    assert summary.total_runs == 768
    assert summary.queued_runs == 768
    queue = (run_dir / "queue.tsv").read_text(encoding="utf-8").splitlines()
    assert len(queue) == 768
    assert len({line.split("\t")[0] for line in queue}) == 768
    assert all(line.split("\t")[5] == "4" for line in queue)

    submit = (run_dir / "map.sub").read_text(encoding="utf-8")
    assert "max_materialize = 25" in submit
    assert "worker/run_esviritu_project.sh" in submit
    assert "request_cpus = $(cpus)" in submit
    assert "request_memory = $(memory_mb)MB" in submit
    assert "request_disk = $(disk_kib)KB" in submit
    assert "transfer_output_files = \"\"" in submit
    assert "preserve_relative_paths = True" in submit
    assert "scripts/validate_esviritu_lge_archive.py" in submit
    assert "src/densovirus_sra/config.py" in submit
    assert "when_to_transfer_output = ON_EXIT" in submit
    assert "--original-spots $(original_spots)" in submit
    assert "--original-reads $(original_reads)" in submit
    assert "--pangenome-sha256 " + PANGENOME_SHA256 in submit
    assert "--filter-sha256 " + FILTER_SHA256 in submit
    assert str(staging / "project" / "results") in submit

    metadata = json.loads((run_dir / "run_metadata.json").read_text())
    assert metadata["counts"] == {"queued": 768, "skipped_complete": 0, "total": 768}
    assert metadata["max_materialize"] == 25
    assert metadata["passes"] == ["sensitivity", "host_filtered"]
    assert metadata["assets"]["image_sha256"] == IMAGE_SHA256
    assert metadata["assets"]["pangenome_sha256"] == PANGENOME_SHA256
    assert metadata["assets"]["filter_sha256"] == FILTER_SHA256
    assert metadata["manifest_sha256"] == hashlib.sha256(MANIFEST.read_bytes()).hexdigest()
    assert metadata["aggregate_requested"]["cpus"] == 768 * 4


def test_renderer_skips_only_a_fully_valid_two_entry_completion(
    tmp_path: Path, monkeypatch
) -> None:
    staging, image, database, filter_dir = _assets(tmp_path)
    results = staging / "project" / "results"
    run = "ERR13760299"
    entries: dict[str, dict[str, str]] = {}
    for pass_name in ("sensitivity", "host_filtered"):
        archive = results / f"{run}.{pass_name}.esviritu-lge.tar.gz"
        archive.parent.mkdir(parents=True, exist_ok=True)
        archive.write_bytes(f"{run}-{pass_name}".encode())
        digest = hashlib.sha256(archive.read_bytes()).hexdigest()
        Path(f"{archive}.sha256").write_text(
            f"{digest}  {archive.name}\n", encoding="utf-8"
        )
        status = results / f"{run}.{pass_name}.status.json"
        status.write_text(
            json.dumps(
                {
                    "run_accession": run,
                    "pass": pass_name,
                    "state": "complete",
                    "archive": archive.name,
                    "archive_sha256": digest,
                }
            ),
            encoding="utf-8",
        )
        entries[pass_name] = {"archive": archive.name, "archive_sha256": digest}
    (results / f"{run}.esviritu-project.status.json").write_text(
        json.dumps({"run_accession": run, "state": "complete", "entries": entries}),
        encoding="utf-8",
    )
    class Validation:
        def __init__(self, pass_name: str, archive_sha256: str) -> None:
            self.run_accession = run
            self.pass_name = pass_name
            self.archive_sha256 = archive_sha256
            self.state = "complete"

    def validate(_archive, _checksum, status_path, verify_bam=True):
        payload = json.loads(status_path.read_text())
        if payload.get("state") != "complete":
            raise ArchiveValidationError("invalid")
        return Validation(payload["pass"], payload["archive_sha256"])

    monkeypatch.setattr(
        "densovirus_sra.esviritu_project_campaign.validate_lge_archive", validate
    )

    summary = render_project_campaign(
        MANIFEST,
        tmp_path / "campaign",
        staging,
        image,
        database,
        filter_dir,
        results_root=results,
    )

    assert summary.queued_runs == 767
    assert run not in (tmp_path / "campaign" / "queue.tsv").read_text()

    (results / f"{run}.host_filtered.status.json").write_text(
        json.dumps({"state": "failed"}), encoding="utf-8"
    )
    rebuilt = render_project_campaign(
        MANIFEST,
        tmp_path / "campaign-invalid",
        staging,
        image,
        database,
        filter_dir,
        results_root=results,
    )
    assert rebuilt.queued_runs == 768


def test_smoke_selection_is_small_and_includes_largest_and_priority_runs() -> None:
    selected = select_project_smoke_runs(MANIFEST)
    accessions = {row["run_accession"] for row in selected}

    assert len(selected) < 10
    assert {"ERR13760016", "ERR13760299", "ERR13760302"} <= accessions
    assert all(row["layout"] == "SE" for row in selected)
