from __future__ import annotations

import hashlib
import io
import json
from pathlib import Path
import tarfile

import pytest

from densovirus_sra.kraken_core_nt_archive import (
    KrakenArchiveValidationError,
    validate_committed_run,
    validate_kraken_archive,
)
from densovirus_sra.kraken_core_nt_method import production_method_id


RUN = "ERR13760299"
METHOD = "a" * 64
DB_LOCK = "b" * 64
CONTAINER = "c" * 64


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_entry(
    tmp_path: Path, database_id: str = "viral-20260626"
) -> tuple[Path, Path, Path]:
    root = f"{RUN}_{database_id.replace('-', '_')}_kraken"
    entry = tmp_path / root
    entry.mkdir(parents=True)
    (entry / "classification.kraken").write_text(
        "C\tr1\t123\t76\t123:4\nU\tr2\t0\t76\t0:0\n", encoding="utf-8"
    )
    (entry / "classification.kreport").write_text(
        "50.00\t1\t1\tU\t0\tunclassified\n50.00\t1\t0\tR\t1\troot\n",
        encoding="utf-8",
    )
    (entry / "classification.bracken").write_text(
        "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
        "virus\t123\tS\t1\t0\t1\t1.0\n",
        encoding="utf-8",
    )
    (entry / "classification.bracken.kreport").write_text(
        "50.00\t1\t1\tS\t123\tvirus\n", encoding="utf-8"
    )
    metrics = {
        "input_reads": 2,
        "input_bases": 152,
        "classified_reads": 1,
        "unclassified_reads": 1,
        "per_read_records": 2,
    }
    manifest = {
        "schema": "kraken-package-v1",
        "run_accession": RUN,
        "database_id": database_id,
        "method_id": METHOD,
        "database_lock_sha256": DB_LOCK,
        "outcome": "classified_with_bracken",
        "bracken_state": "complete",
    }
    provenance = {
        "run_accession": RUN,
        "database_id": database_id,
        "method_id": METHOD,
        "database_lock_sha256": DB_LOCK,
        "container_sha256": CONTAINER,
    }
    for name, value in (
        ("metrics.json", metrics),
        ("manifest.json", manifest),
        ("provenance.json", provenance),
    ):
        (entry / name).write_text(json.dumps(value, sort_keys=True) + "\n")
    members = sorted(path for path in entry.iterdir() if path.name != "checksums.sha256")
    (entry / "checksums.sha256").write_text(
        "".join(f"{digest(path)}  {path.name}\n" for path in members), encoding="utf-8"
    )
    archive = tmp_path / f"{RUN}.{database_id}.kraken-package-v1.{METHOD[:12]}.tar.gz"
    with tarfile.open(archive, "w:gz") as handle:
        handle.add(entry, arcname=root)
    archive_sha = digest(archive)
    checksum = Path(f"{archive}.sha256")
    checksum.write_text(f"{archive_sha}  {archive.name}\n", encoding="utf-8")
    status = tmp_path / f"{RUN}.{database_id}.kraken.status.json"
    status.write_text(
        json.dumps(
            {
                "schema": "kraken-status-v1",
                "state": "complete",
                "outcome": "classified_with_bracken",
                "run_accession": RUN,
                "database_id": database_id,
                "method_id": METHOD,
                "database_lock_sha256": DB_LOCK,
                "archive": archive.name,
                "archive_sha256": archive_sha,
                "counts": {"input": 2, "classified": 1, "unclassified": 1},
            },
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    return archive, checksum, status


@pytest.mark.parametrize("database_id", ["viral-20260626", "core-nt-20251015"])
def test_validates_safe_reconciled_archive(tmp_path: Path, database_id: str) -> None:
    archive, checksum, status = build_entry(tmp_path, database_id)

    result = validate_kraken_archive(archive, checksum, status)

    assert result.run_accession == RUN
    assert result.database_id == database_id
    assert result.outcome == "classified_with_bracken"
    assert result.input_reads == 2
    assert result.classified_reads == 1
    assert result.unclassified_reads == 1


def test_rejects_count_disagreement(tmp_path: Path) -> None:
    archive, checksum, status = build_entry(tmp_path)
    payload = json.loads(status.read_text())
    payload["counts"]["classified"] = 2
    status.write_text(json.dumps(payload) + "\n")

    with pytest.raises(KrakenArchiveValidationError, match="count"):
        validate_kraken_archive(archive, checksum, status)


def test_rejects_unsafe_archive_member(tmp_path: Path) -> None:
    _archive, checksum, status = build_entry(tmp_path)
    archive = tmp_path / f"{RUN}.viral-20260626.kraken-package-v1.{METHOD[:12]}.tar.gz"
    with tarfile.open(archive, "w:gz") as handle:
        info = tarfile.TarInfo("../escape")
        info.size = 1
        handle.addfile(info, io.BytesIO(b"x"))
    checksum.write_text(f"{digest(archive)}  {archive.name}\n")
    payload = json.loads(status.read_text())
    payload["archive_sha256"] = digest(archive)
    status.write_text(json.dumps(payload) + "\n")

    with pytest.raises(KrakenArchiveValidationError, match="unsafe"):
        validate_kraken_archive(archive, checksum, status)


def test_requires_bracken_outputs_only_for_complete_bracken(tmp_path: Path) -> None:
    archive, checksum, status = build_entry(tmp_path)
    entry = tmp_path / f"{RUN}_viral_20260626_kraken"
    (entry / "classification.bracken").unlink()
    (entry / "classification.bracken.kreport").unlink()
    manifest = json.loads((entry / "manifest.json").read_text())
    manifest.update(outcome="zero_classified", bracken_state="not_applicable_zero_classified")
    (entry / "manifest.json").write_text(json.dumps(manifest) + "\n")
    members = sorted(path for path in entry.iterdir() if path.name != "checksums.sha256")
    (entry / "checksums.sha256").write_text(
        "".join(f"{digest(path)}  {path.name}\n" for path in members)
    )
    with tarfile.open(archive, "w:gz") as handle:
        handle.add(entry, arcname=f"{RUN}_viral_20260626_kraken")
    checksum.write_text(f"{digest(archive)}  {archive.name}\n")
    payload = json.loads(status.read_text())
    payload.update(
        outcome="zero_classified",
        archive_sha256=digest(archive),
        counts={"input": 2, "classified": 0, "unclassified": 2},
    )
    status.write_text(json.dumps(payload) + "\n")
    metrics = json.loads((entry / "metrics.json").read_text())
    metrics.update(classified_reads=0, unclassified_reads=2)
    # The archive still contains the earlier metrics; this intentional inconsistency
    # proves the validator does not accept a status-only zero reclassification.
    with pytest.raises(KrakenArchiveValidationError):
        validate_kraken_archive(archive, checksum, status)


def test_rejects_database_identity_disagreement(tmp_path: Path) -> None:
    archive, checksum, status = build_entry(tmp_path)
    payload = json.loads(status.read_text())
    payload["database_id"] = "core-nt-20251015"
    status.write_text(json.dumps(payload) + "\n")

    with pytest.raises(KrakenArchiveValidationError, match="database"):
        validate_kraken_archive(archive, checksum, status)


def test_rejects_unsafe_database_identity(tmp_path: Path) -> None:
    archive, checksum, status = build_entry(tmp_path)
    payload = json.loads(status.read_text())
    payload["database_id"] = "../viral"
    status.write_text(json.dumps(payload) + "\n")

    with pytest.raises(KrakenArchiveValidationError, match="database"):
        validate_kraken_archive(archive, checksum, status)


def test_database_archives_do_not_collide(tmp_path: Path) -> None:
    viral = build_entry(tmp_path / "viral", "viral-20260626")
    core = build_entry(tmp_path / "core", "core-nt-20251015")

    assert viral[0].name != core[0].name
    assert validate_kraken_archive(*viral).database_id == "viral-20260626"
    assert validate_kraken_archive(*core).database_id == "core-nt-20251015"


def test_production_method_id_is_frozen() -> None:
    assert production_method_id() == (
        "b0b7e320689e43c2e58beb09523af0416a73a63336baacfe4ca5b392594f9b50"
    )


def test_expected_identities_reject_obsolete_self_consistent_archive(tmp_path: Path) -> None:
    archive, checksum, status = build_entry(tmp_path, "core-nt-20251015")

    with pytest.raises(KrakenArchiveValidationError, match="expected method"):
        validate_kraken_archive(
            archive,
            checksum,
            status,
            expected_method_id="d" * 64,
            expected_database_lock_sha256=DB_LOCK,
            expected_container_sha256=CONTAINER,
        )


@pytest.mark.parametrize(
    ("keyword", "value", "message"),
    [
        ("expected_database_lock_sha256", "d" * 64, "expected database lock"),
        ("expected_container_sha256", "d" * 64, "expected container"),
    ],
)
def test_expected_identity_mismatch_is_rejected(
    tmp_path: Path, keyword: str, value: str, message: str
) -> None:
    archive, checksum, status = build_entry(tmp_path, "core-nt-20251015")
    expected = {
        "expected_method_id": METHOD,
        "expected_database_lock_sha256": DB_LOCK,
        "expected_container_sha256": CONTAINER,
    }
    expected[keyword] = value

    with pytest.raises(KrakenArchiveValidationError, match=message):
        validate_kraken_archive(archive, checksum, status, **expected)


def test_validates_committed_run_by_status_pointer(tmp_path: Path) -> None:
    build_entry(tmp_path, "core-nt-20251015")

    result = validate_committed_run(
        tmp_path,
        RUN,
        "core-nt-20251015",
        METHOD,
        DB_LOCK,
        CONTAINER,
    )

    assert result.run_accession == RUN
    assert result.method_id == METHOD
