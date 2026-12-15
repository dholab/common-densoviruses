"""Fail-closed validation for one Kraken2/core-nt evidence package."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import tarfile


ARCHIVE_RE = re.compile(
    r"^(?P<run>ERR[0-9]+)\.(?P<database>[a-z0-9]+(?:-[a-z0-9]+)*)\."
    r"kraken-package-v1\.(?P<method>[0-9a-f]{12})\.tar\.gz$"
)
OUTCOMES = {
    "classified_with_bracken",
    "classified_no_species_estimate",
    "zero_classified",
}


class KrakenArchiveValidationError(ValueError):
    """Raised when a Kraken evidence package is unsafe or inconsistent."""


@dataclass(frozen=True)
class KrakenArchiveValidation:
    run_accession: str
    database_id: str
    outcome: str
    method_id: str
    archive_sha256: str
    input_reads: int
    classified_reads: int
    unclassified_reads: int
    members: int


def sha256_file(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def _json_bytes(value: bytes, label: str) -> dict[str, object]:
    try:
        payload = json.loads(value.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise KrakenArchiveValidationError(f"invalid {label}") from exc
    if not isinstance(payload, dict):
        raise KrakenArchiveValidationError(f"{label} must be a JSON object")
    return payload


def _json_path(path: Path, label: str) -> dict[str, object]:
    try:
        return _json_bytes(path.read_bytes(), label)
    except OSError as exc:
        raise KrakenArchiveValidationError(f"missing {label}") from exc


def _safe_name(member: tarfile.TarInfo) -> str:
    raw = member.name
    path = PurePosixPath(raw)
    if "\\" in raw or path.is_absolute() or ".." in path.parts:
        raise KrakenArchiveValidationError(f"unsafe archive member: {raw}")
    if not (member.isfile() or member.isdir()):
        raise KrakenArchiveValidationError(f"unsafe archive member type: {raw}")
    normalized = str(path).rstrip("/")
    if normalized in {"", "."}:
        raise KrakenArchiveValidationError("unsafe empty archive member")
    return normalized


def _read(handle: tarfile.TarFile, member: tarfile.TarInfo) -> bytes:
    source = handle.extractfile(member)
    if source is None:
        raise KrakenArchiveValidationError(f"unreadable archive member: {member.name}")
    return source.read()


def _sha_member(handle: tarfile.TarFile, member: tarfile.TarInfo) -> str:
    source = handle.extractfile(member)
    if source is None:
        raise KrakenArchiveValidationError(f"unreadable archive member: {member.name}")
    value = hashlib.sha256()
    for chunk in iter(lambda: source.read(1024 * 1024), b""):
        value.update(chunk)
    return value.hexdigest()


def _positive_int(value: object, label: str, *, allow_zero: bool = True) -> int:
    if not isinstance(value, int) or isinstance(value, bool):
        raise KrakenArchiveValidationError(f"invalid {label} count")
    if value < 0 or (not allow_zero and value == 0):
        raise KrakenArchiveValidationError(f"invalid {label} count")
    return value


def validate_kraken_archive(
    archive: Path,
    checksum_path: Path,
    status_path: Path,
    *,
    expected_method_id: str | None = None,
    expected_database_lock_sha256: str | None = None,
    expected_container_sha256: str | None = None,
) -> KrakenArchiveValidation:
    """Validate package safety, identities, checksums, and read accounting."""
    match = ARCHIVE_RE.fullmatch(archive.name)
    if not match:
        raise KrakenArchiveValidationError(f"unexpected archive name: {archive.name}")
    run = match.group("run")
    database_id = match.group("database")
    if status_path.name != f"{run}.{database_id}.kraken.status.json":
        raise KrakenArchiveValidationError("status database identity disagreement")
    try:
        checksum = checksum_path.read_text(encoding="utf-8").split()
    except OSError as exc:
        raise KrakenArchiveValidationError("missing archive checksum") from exc
    observed_sha = sha256_file(archive)
    if (
        len(checksum) != 2
        or checksum[0] != observed_sha
        or checksum[1].lstrip("*") != archive.name
    ):
        raise KrakenArchiveValidationError("archive checksum disagreement")

    status = _json_path(status_path, "status")
    outcome = status.get("outcome")
    method_id = status.get("method_id")
    db_lock = status.get("database_lock_sha256")
    status_database = status.get("database_id")
    if (
        not isinstance(status_database, str)
        or not re.fullmatch(r"[a-z0-9]+(?:-[a-z0-9]+)*", status_database)
        or status_database != database_id
    ):
        raise KrakenArchiveValidationError("status database identity disagreement")
    if (
        status.get("schema") != "kraken-status-v1"
        or status.get("state") != "complete"
        or outcome not in OUTCOMES
    ):
        raise KrakenArchiveValidationError("invalid completion state or outcome")
    if (
        status.get("run_accession") != run
        or status.get("archive") != archive.name
        or status.get("archive_sha256") != observed_sha
        or not isinstance(method_id, str)
        or not re.fullmatch(r"[0-9a-f]{64}", method_id)
        or method_id[:12] != match.group("method")
        or not isinstance(db_lock, str)
        or not re.fullmatch(r"[0-9a-f]{64}", db_lock)
    ):
        raise KrakenArchiveValidationError("status identity disagreement")
    if expected_method_id is not None and method_id != expected_method_id:
        raise KrakenArchiveValidationError("expected method identity disagreement")
    if expected_database_lock_sha256 is not None and db_lock != expected_database_lock_sha256:
        raise KrakenArchiveValidationError("expected database lock identity disagreement")
    counts = status.get("counts")
    if not isinstance(counts, dict):
        raise KrakenArchiveValidationError("missing status counts")
    input_reads = _positive_int(counts.get("input"), "input", allow_zero=False)
    classified = _positive_int(counts.get("classified"), "classified")
    unclassified = _positive_int(counts.get("unclassified"), "unclassified")
    if classified + unclassified != input_reads:
        raise KrakenArchiveValidationError("status count disagreement")

    try:
        handle = tarfile.open(archive, "r:gz")
    except (OSError, tarfile.TarError) as exc:
        raise KrakenArchiveValidationError("unreadable gzip archive") from exc
    with handle:
        members = handle.getmembers()
        names = [_safe_name(member) for member in members]
        if len(names) != len(set(names)):
            raise KrakenArchiveValidationError("duplicate archive members")
        root = f"{run}_{database_id.replace('-', '_')}_kraken"
        if {PurePosixPath(name).parts[0] for name in names} != {root}:
            raise KrakenArchiveValidationError("archive has unexpected top-level root")
        by_name = {name: member for name, member in zip(names, members)}
        required = {
            "classification.kraken",
            "classification.kreport",
            "manifest.json",
            "metrics.json",
            "provenance.json",
            "checksums.sha256",
        }
        if outcome == "classified_with_bracken":
            required |= {"classification.bracken", "classification.bracken.kreport"}
        missing = [name for name in required if f"{root}/{name}" not in by_name]
        if missing:
            raise KrakenArchiveValidationError(
                "archive missing required outputs: " + ", ".join(sorted(missing))
            )
        manifest = _json_bytes(_read(handle, by_name[f"{root}/manifest.json"]), "manifest")
        metrics = _json_bytes(_read(handle, by_name[f"{root}/metrics.json"]), "metrics")
        provenance = _json_bytes(
            _read(handle, by_name[f"{root}/provenance.json"]), "provenance"
        )
        if (
            expected_container_sha256 is not None
            and provenance.get("container_sha256") != expected_container_sha256
        ):
            raise KrakenArchiveValidationError("expected container identity disagreement")
        for payload, label in (
            (manifest, "manifest"),
            (provenance, "provenance"),
        ):
            if (
                payload.get("run_accession") != run
                or payload.get("database_id") != database_id
                or payload.get("method_id") != method_id
                or payload.get("database_lock_sha256") != db_lock
            ):
                raise KrakenArchiveValidationError(f"{label} identity disagreement")
        if manifest.get("schema") != "kraken-package-v1":
            raise KrakenArchiveValidationError("invalid manifest schema")
        if manifest.get("outcome") != outcome:
            raise KrakenArchiveValidationError("manifest outcome disagreement")
        metric_input = _positive_int(metrics.get("input_reads"), "metric input", allow_zero=False)
        metric_classified = _positive_int(metrics.get("classified_reads"), "metric classified")
        metric_unclassified = _positive_int(
            metrics.get("unclassified_reads"), "metric unclassified"
        )
        per_read_records = _positive_int(
            metrics.get("per_read_records"), "per-read record"
        )
        if (metric_input, metric_classified, metric_unclassified, per_read_records) != (
            input_reads,
            classified,
            unclassified,
            input_reads,
        ):
            raise KrakenArchiveValidationError("archive count disagreement")
        kraken_member = by_name[f"{root}/classification.kraken"]
        kraken_stream = handle.extractfile(kraken_member)
        if kraken_stream is None:
            raise KrakenArchiveValidationError("unreadable per-read classifications")
        line_count = 0
        observed_classified = 0
        observed_unclassified = 0
        invalid_labels = 0
        for line in kraken_stream:
            if not line.strip():
                continue
            line_count += 1
            label = line.split(b"\t", 1)[0]
            if label == b"C":
                observed_classified += 1
            elif label == b"U":
                observed_unclassified += 1
            else:
                invalid_labels += 1
        if (
            line_count != input_reads
            or observed_classified != classified
            or observed_unclassified != unclassified
            or invalid_labels
        ):
            raise KrakenArchiveValidationError("per-read classification count disagreement")

        checksum_text = _read(handle, by_name[f"{root}/checksums.sha256"])
        expected: dict[str, str] = {}
        for line in checksum_text.decode("utf-8").splitlines():
            fields = line.split()
            if len(fields) != 2 or not re.fullmatch(r"[0-9a-f]{64}", fields[0]):
                raise KrakenArchiveValidationError("invalid internal checksum manifest")
            name = fields[1].lstrip("*")
            if name in expected or "/" in name or name == "checksums.sha256":
                raise KrakenArchiveValidationError("invalid internal checksum member")
            expected[name] = fields[0]
        regular = {
            PurePosixPath(name).name
            for name, member in by_name.items()
            if member.isfile() and PurePosixPath(name).name != "checksums.sha256"
        }
        if set(expected) != regular:
            raise KrakenArchiveValidationError("internal checksum inventory disagreement")
        for name, expected_sha in expected.items():
            observed = _sha_member(handle, by_name[f"{root}/{name}"])
            if observed != expected_sha:
                raise KrakenArchiveValidationError(f"internal checksum disagreement: {name}")

    return KrakenArchiveValidation(
        run_accession=run,
        database_id=database_id,
        outcome=str(outcome),
        method_id=method_id,
        archive_sha256=observed_sha,
        input_reads=input_reads,
        classified_reads=classified,
        unclassified_reads=unclassified,
        members=len(names),
    )


def validate_committed_run(
    results_root: Path,
    run_accession: str,
    database_id: str,
    expected_method_id: str,
    expected_database_lock_sha256: str,
    expected_container_sha256: str,
) -> KrakenArchiveValidation:
    """Resolve and strictly validate one status-last committed result triple."""
    status = results_root / f"{run_accession}.{database_id}.kraken.status.json"
    payload = _json_path(status, "status")
    archive_name = payload.get("archive")
    if (
        not isinstance(archive_name, str)
        or PurePosixPath(archive_name).name != archive_name
    ):
        raise KrakenArchiveValidationError("invalid committed archive pointer")
    archive = results_root / archive_name
    return validate_kraken_archive(
        archive,
        Path(f"{archive}.sha256"),
        status,
        expected_method_id=expected_method_id,
        expected_database_lock_sha256=expected_database_lock_sha256,
        expected_container_sha256=expected_container_sha256,
    )
