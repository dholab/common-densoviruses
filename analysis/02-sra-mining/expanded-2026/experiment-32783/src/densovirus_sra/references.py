"""Retrieve, normalize, and record exact-version densovirus references."""

from __future__ import annotations

import csv
from dataclasses import dataclass
import hashlib
import os
from pathlib import Path
import time
from typing import Sequence
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen


EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


@dataclass(frozen=True)
class ReferenceRecord:
    requested_accession: str
    accession_version: str
    description: str
    sequence: str

    @property
    def sha256(self) -> str:
        return hashlib.sha256(self.sequence.encode("ascii")).hexdigest()


def _parse_fasta(text: str) -> list[tuple[str, str, str]]:
    parsed: list[tuple[str, str, str]] = []
    identifier: str | None = None
    description = ""
    chunks: list[str] = []
    for line_number, raw_line in enumerate(text.splitlines(), 1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if identifier is not None:
                parsed.append((identifier, description, "".join(chunks).upper()))
            header = line[1:].strip()
            if not header:
                raise ValueError(f"empty FASTA header at line {line_number}")
            parts = header.split(maxsplit=1)
            identifier = parts[0]
            description = parts[1] if len(parts) == 2 else ""
            chunks = []
        elif identifier is None:
            raise ValueError(f"sequence before FASTA header at line {line_number}")
        else:
            sequence_line = line.replace(" ", "").upper()
            if not sequence_line.isalpha():
                raise ValueError(f"invalid FASTA sequence at line {line_number}")
            chunks.append(sequence_line)
    if identifier is not None:
        parsed.append((identifier, description, "".join(chunks).upper()))
    if not parsed:
        raise ValueError("NCBI response contains no FASTA records")
    if any(not sequence for _, _, sequence in parsed):
        raise ValueError("NCBI response contains an empty FASTA sequence")
    return parsed


def normalize_records(text: str, requested: Sequence[str]) -> list[ReferenceRecord]:
    """Match NCBI FASTA records to requests and retain exact versions."""
    parsed = _parse_fasta(text)
    identifiers = [identifier for identifier, _, _ in parsed]
    duplicates = sorted({value for value in identifiers if identifiers.count(value) > 1})
    if duplicates:
        raise ValueError(f"duplicate FASTA record(s): {', '.join(duplicates)}")

    requested_to_record: dict[str, tuple[str, str, str]] = {}
    matched_identifiers: set[str] = set()
    for request in requested:
        if "." in request:
            matches = [record for record in parsed if record[0] == request]
        else:
            matches = [record for record in parsed if record[0].split(".", 1)[0] == request]
        if len(matches) > 1:
            raise ValueError(f"duplicate response records match {request}")
        if len(matches) == 1:
            requested_to_record[request] = matches[0]
            matched_identifiers.add(matches[0][0])

    missing = [request for request in requested if request not in requested_to_record]
    if missing:
        raise ValueError(f"missing requested FASTA record(s): {', '.join(missing)}")
    unexpected = [identifier for identifier in identifiers if identifier not in matched_identifiers]
    if unexpected:
        raise ValueError(f"unexpected FASTA record(s): {', '.join(unexpected)}")

    return [
        ReferenceRecord(
            requested_accession=request,
            accession_version=requested_to_record[request][0],
            description=requested_to_record[request][1],
            sequence=requested_to_record[request][2],
        )
        for request in requested
    ]


def _download(url: str, attempts: int = 4) -> str:
    headers = {
        "User-Agent": "dholab-experiment-32783/1.0 (densovirus SRA remapping)"
    }
    last_error: Exception | None = None
    for attempt in range(attempts):
        try:
            with urlopen(Request(url, headers=headers), timeout=60) as response:
                return response.read().decode("utf-8")
        except (HTTPError, URLError, TimeoutError) as exc:
            last_error = exc
            if attempt + 1 < attempts:
                time.sleep(2**attempt)
    raise RuntimeError(f"NCBI reference retrieval failed after {attempts} attempts") from last_error


def fetch_references(
    requested: Sequence[str], cache_path: Path, refresh: bool = False
) -> list[ReferenceRecord]:
    """Fetch a cached NCBI nuccore FASTA response and normalize it."""
    if cache_path.exists() and not refresh:
        text = cache_path.read_text()
    else:
        parameters = {
            "db": "nuccore",
            "id": ",".join(requested),
            "rettype": "fasta",
            "retmode": "text",
            "tool": "dholab_experiment_32783",
        }
        if email := os.environ.get("NCBI_EMAIL"):
            parameters["email"] = email
        if api_key := os.environ.get("NCBI_API_KEY"):
            parameters["api_key"] = api_key
        text = _download(f"{EFETCH_URL}?{urlencode(parameters)}")
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(text)
    return normalize_records(text, requested)


def write_reference_bundle(
    records: Sequence[ReferenceRecord], fasta_path: Path, provenance_path: Path
) -> None:
    """Write normalized FASTA and sequence-level provenance."""
    fasta_path.parent.mkdir(parents=True, exist_ok=True)
    provenance_path.parent.mkdir(parents=True, exist_ok=True)
    with fasta_path.open("w", encoding="ascii", newline="\n") as handle:
        for record in records:
            handle.write(f">{record.accession_version}\n")
            for offset in range(0, len(record.sequence), 80):
                handle.write(record.sequence[offset : offset + 80] + "\n")
    with provenance_path.open("w", encoding="utf-8", newline="") as handle:
        fields = [
            "requested_accession",
            "accession_version",
            "length",
            "sha256",
            "description",
        ]
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for record in records:
            writer.writerow(
                {
                    "requested_accession": record.requested_accession,
                    "accession_version": record.accession_version,
                    "length": len(record.sequence),
                    "sha256": record.sha256,
                    "description": record.description,
                }
            )
