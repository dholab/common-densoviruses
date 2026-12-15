"""Fail-closed validation for one transferable EsViritu/LGE archive entry."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import subprocess
import tarfile
import tempfile


ARCHIVE_RE = re.compile(
    r"^(?P<run>ERR[0-9]+)\.(?P<pass>sensitivity|host_filtered)\.esviritu-lge\.tar\.gz$"
)


class ArchiveValidationError(ValueError):
    """Raised when an entry archive is unsafe, incomplete, or inconsistent."""


@dataclass(frozen=True)
class ArchiveValidation:
    run_accession: str
    pass_name: str
    state: str
    sample: str
    archive_sha256: str
    has_bam: bool
    members: int


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _load_json(path: Path, label: str) -> dict[str, object]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ArchiveValidationError(f"invalid {label}: {path}") from exc
    if not isinstance(value, dict):
        raise ArchiveValidationError(f"{label} must be a JSON object")
    return value


def _member_name(member: tarfile.TarInfo) -> str:
    raw = member.name
    if "\\" in raw:
        raise ArchiveValidationError(f"unsafe archive member path: {raw}")
    path = PurePosixPath(raw)
    if path.is_absolute() or ".." in path.parts:
        raise ArchiveValidationError(f"unsafe archive member path: {raw}")
    normalized = str(path)
    if normalized in {"", "."}:
        raise ArchiveValidationError("archive contains an empty root member")
    if not (member.isfile() or member.isdir()):
        raise ArchiveValidationError(f"archive contains a link or special member: {raw}")
    return normalized.rstrip("/")


def _read_member(handle: tarfile.TarFile, member: tarfile.TarInfo) -> bytes:
    extracted = handle.extractfile(member)
    if extracted is None:
        raise ArchiveValidationError(f"archive member is not readable: {member.name}")
    return extracted.read()


def validate_lge_archive(
    archive: Path,
    checksum_path: Path,
    status_path: Path,
    *,
    verify_bam: bool = True,
) -> ArchiveValidation:
    """Validate archive security, identity, evidence, and external checksums."""
    match = ARCHIVE_RE.fullmatch(archive.name)
    if not match:
        raise ArchiveValidationError(f"unexpected archive name: {archive.name}")
    run = match.group("run")
    pass_name = match.group("pass")
    sample = f"{run}_{pass_name}"
    try:
        checksum_fields = checksum_path.read_text(encoding="utf-8").split()
    except OSError as exc:
        raise ArchiveValidationError("missing archive checksum") from exc
    if (
        len(checksum_fields) != 2
        or not re.fullmatch(r"[0-9a-f]{64}", checksum_fields[0])
        or checksum_fields[1].lstrip("*") != archive.name
    ):
        raise ArchiveValidationError("invalid archive checksum sidecar")
    observed_archive_sha = sha256_file(archive)
    if checksum_fields[0] != observed_archive_sha:
        raise ArchiveValidationError("archive checksum disagreement")

    status = _load_json(status_path, "entry status")
    state = status.get("state")
    if state not in {"complete", "no_hits"}:
        raise ArchiveValidationError(f"invalid entry state: {state!r}")
    if (
        status.get("run_accession") != run
        or status.get("pass") != pass_name
        or status.get("archive") != archive.name
        or status.get("archive_sha256") != observed_archive_sha
    ):
        raise ArchiveValidationError("entry status disagrees with archive identity")

    try:
        handle = tarfile.open(archive, "r:gz")
    except (OSError, tarfile.TarError) as exc:
        raise ArchiveValidationError("archive is not a readable gzip tar") from exc
    with handle:
        members = handle.getmembers()
        names = [_member_name(member) for member in members]
        if len(names) != len(set(names)):
            raise ArchiveValidationError("archive contains duplicate member names")
        roots = {PurePosixPath(name).parts[0] for name in names}
        if roots != {sample}:
            raise ArchiveValidationError(
                f"archive must contain exactly one top-level directory named {sample}"
            )
        by_name = {name: member for name, member in zip(names, members)}
        required = {
            f"{sample}/manifest.json",
            f"{sample}/esviritu.log",
            f"{sample}/{sample}.detected_virus.info.tsv",
        }
        for screen in ("raw", "coordinate_deduplicated"):
            required.update(
                {
                    f"{sample}/damage/{screen}/summary.json",
                    f"{sample}/damage/{screen}/terminal-substitutions.tsv",
                    f"{sample}/damage/{screen}/accession-summary.tsv",
                }
            )
        missing = sorted(required.difference(by_name))
        if missing:
            raise ArchiveValidationError(f"archive lacks required members: {missing}")

        try:
            manifest = json.loads(
                _read_member(handle, by_name[f"{sample}/manifest.json"]).decode("utf-8")
            )
        except (UnicodeDecodeError, json.JSONDecodeError) as exc:
            raise ArchiveValidationError("invalid archive manifest") from exc
        if not isinstance(manifest, dict):
            raise ArchiveValidationError("archive manifest must be a JSON object")
        if (
            manifest.get("run_accession") != run
            or manifest.get("pass") != pass_name
            or manifest.get("sample") != sample
            or manifest.get("state") != state
        ):
            raise ArchiveValidationError("archive manifest identity disagreement")

        detection = _read_member(
            handle, by_name[f"{sample}/{sample}.detected_virus.info.tsv"]
        ).decode("utf-8", errors="strict")
        header = detection.splitlines()[0].split("\t") if detection.splitlines() else []
        if not {"sample_ID", "Accession", "Assembly", "read_count"} <= set(header):
            raise ArchiveValidationError("detection table lacks required header columns")

        bam_members = [name for name in names if name.endswith(".bam")]
        bai_members = [name for name in names if name.endswith(".bai")]
        expected_bam = f"{sample}/{sample}_temp/{sample}.third.filt.sorted.bam"
        expected_bai = f"{expected_bam}.bai"
        if state == "no_hits":
            if bam_members or bai_members or manifest.get("bam") is not None:
                raise ArchiveValidationError("no-hit entry must not contain a BAM or index")
            has_bam = False
        else:
            if bam_members != [expected_bam] or bai_members != [expected_bai]:
                raise ArchiveValidationError("entry must contain only the final BAM and BAI")
            if manifest.get("bam") != str(PurePosixPath(expected_bam).relative_to(sample)):
                raise ArchiveValidationError("manifest BAM path disagreement")
            bam_bytes = _read_member(handle, by_name[expected_bam])
            bai_bytes = _read_member(handle, by_name[expected_bai])
            if hashlib.sha256(bam_bytes).hexdigest() != manifest.get("bam_sha256"):
                raise ArchiveValidationError("BAM checksum disagreement")
            if hashlib.sha256(bai_bytes).hexdigest() != manifest.get("bai_sha256"):
                raise ArchiveValidationError("BAI checksum disagreement")
            has_bam = True

    if verify_bam and has_bam:
        with tempfile.TemporaryDirectory(prefix="esviritu-lge-validate-") as temporary:
            root = Path(temporary)
            with tarfile.open(archive, "r:gz") as handle:
                handle.extract(by_name[expected_bam], root, filter="data")
                handle.extract(by_name[expected_bai], root, filter="data")
            bam_path = root / expected_bam
            completed = subprocess.run(
                ["samtools", "quickcheck", "-v", str(bam_path)],
                text=True,
                capture_output=True,
            )
            if completed.returncode:
                raise ArchiveValidationError(
                    f"samtools quickcheck rejected final BAM: {completed.stderr.strip()}"
                )
            completed = subprocess.run(
                ["samtools", "idxstats", str(bam_path)],
                text=True,
                capture_output=True,
            )
            if completed.returncode:
                raise ArchiveValidationError(
                    f"samtools rejected BAM index: {completed.stderr.strip()}"
                )

    return ArchiveValidation(
        run_accession=run,
        pass_name=pass_name,
        state=str(state),
        sample=sample,
        archive_sha256=observed_archive_sha,
        has_bam=has_bam,
        members=len(names),
    )
