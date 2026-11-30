from __future__ import annotations

import hashlib
import io
import json
from pathlib import Path
import subprocess
import tarfile

import pytest

from densovirus_sra.esviritu_lge_archive import ArchiveValidationError, validate_lge_archive


RUN = "ERR13760299"
PASS = "sensitivity"
SAMPLE = f"{RUN}_{PASS}"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_bam(root: Path) -> tuple[Path, Path]:
    sam = root / "fixture.sam"
    sam.write_text(
        "@HD\tVN:1.6\tSO:coordinate\n"
        "@SQ\tSN:ACC1.1\tLN:10\n"
        "read\t0\tACC1.1\t1\t60\t10M\t*\t0\t0\tCAACCGGTTG\tIIIIIIIIII\n",
        encoding="utf-8",
    )
    bam = root / f"{SAMPLE}.third.filt.sorted.bam"
    subprocess.run(["samtools", "view", "-b", "-o", bam, sam], check=True)
    subprocess.run(["samtools", "index", bam], check=True)
    return bam, Path(f"{bam}.bai")


def create_entry(tmp_path: Path, *, state: str = "complete") -> tuple[Path, Path, Path]:
    entry = tmp_path / SAMPLE
    temp = entry / f"{SAMPLE}_temp"
    damage = entry / "damage"
    temp.mkdir(parents=True)
    for screen in ("raw", "coordinate_deduplicated"):
        screen_dir = damage / screen
        screen_dir.mkdir(parents=True)
        (screen_dir / "summary.json").write_text("{}\n", encoding="utf-8")
        (screen_dir / "terminal-substitutions.tsv").write_text(
            "entity_type\tentity_id\n", encoding="utf-8"
        )
        (screen_dir / "accession-summary.tsv").write_text(
            "accession\tassembly\n", encoding="utf-8"
        )
    detection = entry / f"{SAMPLE}.detected_virus.info.tsv"
    detection.write_text("sample_ID\tAccession\tAssembly\tread_count\n", encoding="utf-8")
    (entry / "esviritu.log").write_text("complete\n", encoding="utf-8")
    bam_relative = None
    bam_sha = None
    bai_sha = None
    if state == "complete":
        bam, bai = build_bam(tmp_path)
        target_bam = temp / bam.name
        target_bai = temp / bai.name
        target_bam.write_bytes(bam.read_bytes())
        target_bai.write_bytes(bai.read_bytes())
        bam_relative = str(target_bam.relative_to(entry))
        bam_sha = sha256(target_bam)
        bai_sha = sha256(target_bai)
    manifest = {
        "run_accession": RUN,
        "pass": PASS,
        "sample": SAMPLE,
        "state": state,
        "bam": bam_relative,
        "bam_sha256": bam_sha,
        "bai_sha256": bai_sha,
    }
    (entry / "manifest.json").write_text(
        json.dumps(manifest, sort_keys=True) + "\n", encoding="utf-8"
    )
    archive = tmp_path / f"{RUN}.{PASS}.esviritu-lge.tar.gz"
    with tarfile.open(archive, "w:gz") as handle:
        handle.add(entry, arcname=SAMPLE)
    digest = sha256(archive)
    checksum = Path(f"{archive}.sha256")
    checksum.write_text(f"{digest}  {archive.name}\n", encoding="utf-8")
    status = tmp_path / f"{RUN}.{PASS}.status.json"
    status.write_text(
        json.dumps(
            {
                "run_accession": RUN,
                "pass": PASS,
                "state": state,
                "archive": archive.name,
                "archive_sha256": digest,
            }
        ),
        encoding="utf-8",
    )
    return archive, checksum, status


def repack(entry: Path, archive: Path, checksum: Path, status: Path) -> None:
    with tarfile.open(archive, "w:gz") as handle:
        handle.add(entry, arcname=entry.name)
    digest = sha256(archive)
    checksum.write_text(f"{digest}  {archive.name}\n", encoding="utf-8")
    payload = json.loads(status.read_text())
    payload["archive_sha256"] = digest
    status.write_text(json.dumps(payload), encoding="utf-8")


@pytest.mark.parametrize("state", ["complete", "no_hits"])
def test_valid_hit_and_no_hit_archives(tmp_path: Path, state: str) -> None:
    archive, checksum, status = create_entry(tmp_path, state=state)

    result = validate_lge_archive(archive, checksum, status, verify_bam=True)

    assert result.run_accession == RUN
    assert result.pass_name == PASS
    assert result.state == state
    assert result.has_bam is (state == "complete")


@pytest.mark.parametrize(
    ("member_name", "member_type"),
    [
        ("../escape", "file"),
        ("/absolute", "file"),
        (f"{SAMPLE}/link", "symlink"),
        (f"{SAMPLE}/hard", "hardlink"),
        (f"{SAMPLE}/fifo", "fifo"),
        (f"other/file", "file"),
    ],
)
def test_rejects_unsafe_members_and_multiple_roots(
    tmp_path: Path, member_name: str, member_type: str
) -> None:
    archive, checksum, status = create_entry(tmp_path)
    with tarfile.open(archive, "a:gz") if False else tarfile.open(
        tmp_path / "unsafe.tar.gz", "w:gz"
    ) as handle:
        info = tarfile.TarInfo(member_name)
        if member_type == "symlink":
            info.type = tarfile.SYMTYPE
            info.linkname = "target"
            handle.addfile(info)
        elif member_type == "hardlink":
            info.type = tarfile.LNKTYPE
            info.linkname = "target"
            handle.addfile(info)
        elif member_type == "fifo":
            info.type = tarfile.FIFOTYPE
            handle.addfile(info)
        else:
            payload = b"x"
            info.size = len(payload)
            handle.addfile(info, io.BytesIO(payload))
    unsafe = tmp_path / "unsafe.tar.gz"
    digest = sha256(unsafe)
    checksum.write_text(f"{digest}  {unsafe.name}\n", encoding="utf-8")
    payload = json.loads(status.read_text())
    payload.update(archive=unsafe.name, archive_sha256=digest)
    status.write_text(json.dumps(payload), encoding="utf-8")

    with pytest.raises(ArchiveValidationError):
        validate_lge_archive(unsafe, checksum, status, verify_bam=False)


def test_rejects_duplicate_members_and_unexpected_bam(tmp_path: Path) -> None:
    _archive, checksum, status = create_entry(tmp_path)
    bad = tmp_path / "duplicate.tar.gz"
    with tarfile.open(bad, "w:gz") as handle:
        info = tarfile.TarInfo(f"{SAMPLE}/manifest.json")
        payload = b"{}"
        info.size = len(payload)
        handle.addfile(info, io.BytesIO(payload))
        handle.addfile(info, io.BytesIO(payload))
        extra = tarfile.TarInfo(f"{SAMPLE}/{SAMPLE}.second.sorted.bam")
        extra.size = 1
        handle.addfile(extra, io.BytesIO(b"x"))
    digest = sha256(bad)
    checksum.write_text(f"{digest}  {bad.name}\n", encoding="utf-8")
    payload = json.loads(status.read_text())
    payload.update(archive=bad.name, archive_sha256=digest)
    status.write_text(json.dumps(payload), encoding="utf-8")

    with pytest.raises(ArchiveValidationError, match="duplicate"):
        validate_lge_archive(bad, checksum, status, verify_bam=False)


def test_rejects_missing_index_damage_and_checksum_disagreement(tmp_path: Path) -> None:
    archive, checksum, status = create_entry(tmp_path)
    checksum.write_text(f"{'0' * 64}  {archive.name}\n", encoding="utf-8")
    with pytest.raises(ArchiveValidationError, match="checksum"):
        validate_lge_archive(archive, checksum, status, verify_bam=False)

    entry = tmp_path / SAMPLE
    Path(next(entry.glob(f"{SAMPLE}_temp/*.bai"))).unlink()
    (entry / "damage" / "raw" / "summary.json").unlink()
    with tarfile.open(archive, "w:gz") as handle:
        handle.add(entry, arcname=SAMPLE)
    digest = sha256(archive)
    checksum.write_text(f"{digest}  {archive.name}\n", encoding="utf-8")
    payload = json.loads(status.read_text())
    payload["archive_sha256"] = digest
    status.write_text(json.dumps(payload), encoding="utf-8")
    with pytest.raises(ArchiveValidationError):
        validate_lge_archive(archive, checksum, status, verify_bam=False)


def test_rejects_unexpected_earlier_bam_and_corrupt_final_bam(tmp_path: Path) -> None:
    archive, checksum, status = create_entry(tmp_path)
    entry = tmp_path / SAMPLE
    (entry / f"{SAMPLE}.second.sorted.bam").write_bytes(b"unexpected")
    repack(entry, archive, checksum, status)
    with pytest.raises(ArchiveValidationError, match="only the final BAM"):
        validate_lge_archive(archive, checksum, status, verify_bam=False)

    (entry / f"{SAMPLE}.second.sorted.bam").unlink()
    bam = entry / f"{SAMPLE}_temp" / f"{SAMPLE}.third.filt.sorted.bam"
    bam.write_bytes(b"not a BAM")
    manifest_path = entry / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["bam_sha256"] = sha256(bam)
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    repack(entry, archive, checksum, status)
    with pytest.raises(ArchiveValidationError, match="quickcheck"):
        validate_lge_archive(archive, checksum, status, verify_bam=True)
