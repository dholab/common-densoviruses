"""Fetch and normalize NCBI SRA RunInfo and BioSample metadata."""

from __future__ import annotations

import csv
from dataclasses import asdict, dataclass, replace
from decimal import Decimal, InvalidOperation
import io
import json
import os
from pathlib import Path
import time
from typing import Iterable, Sequence
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET


EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"


@dataclass(frozen=True)
class RunMetadata:
    run_accession: str
    biosample: str = ""
    bioproject: str = ""
    submission: str = ""
    submitter: str = ""
    release_date: str = ""
    organism: str = ""
    sample_name: str = ""
    source_name: str = ""
    platform: str = ""
    instrument: str = ""
    library_strategy: str = ""
    library_source: str = ""
    library_selection: str = ""
    library_name: str = ""
    layout: str = ""
    spots: int | None = None
    bases: int | None = None
    average_bases_per_read: float | None = None
    reported_bytes: int | None = None
    metadata_status: str = "ok"
    biosample_status: str = "not_fetched"


@dataclass(frozen=True)
class BioSampleMetadata:
    accession: str
    source_name: str
    sample_name: str
    submitter: str
    submission_date: str
    title: str
    status: str


RUN_METADATA_FIELDS = tuple(RunMetadata.__dataclass_fields__)
BIOSAMPLE_FIELDS = tuple(BioSampleMetadata.__dataclass_fields__)


def _integer(value: str | None) -> int | None:
    if value is None or not value.strip():
        return None
    try:
        return int(value)
    except ValueError:
        return None


def _reported_bytes(value: str | None) -> int | None:
    if value is None or not value.strip():
        return None
    try:
        number = Decimal(value)
    except InvalidOperation:
        return None
    if number <= 0:
        return None
    return int(number * 1_000_000)


def _layout(value: str) -> str:
    normalized = value.strip().upper()
    return {"PAIRED": "PE", "SINGLE": "SE"}.get(normalized, normalized)


def parse_runinfo_csv(text: str, requested: Sequence[str]) -> list[RunMetadata]:
    """Normalize RunInfo while retaining explicit rows for missing accessions."""
    returned: dict[str, RunMetadata] = {}
    requested_set = set(requested)
    for raw in csv.DictReader(io.StringIO(text)):
        accession = (raw.get("Run") or "").strip()
        if not accession or accession not in requested_set:
            continue
        if accession in returned:
            raise ValueError(f"duplicate RunInfo row for {accession}")
        layout = _layout(raw.get("LibraryLayout") or "")
        average_spot = None
        avg_raw = raw.get("avgLength")
        if avg_raw and avg_raw.strip():
            try:
                average_spot = float(avg_raw)
            except ValueError:
                average_spot = None
        average_read = (
            average_spot / 2
            if average_spot is not None and layout == "PE"
            else average_spot
        )
        returned[accession] = RunMetadata(
            run_accession=accession,
            biosample=(raw.get("BioSample") or "").strip(),
            bioproject=(raw.get("BioProject") or "").strip(),
            submission=(raw.get("Submission") or "").strip(),
            submitter=(raw.get("CenterName") or "").strip(),
            release_date=(raw.get("ReleaseDate") or "").strip(),
            organism=(raw.get("ScientificName") or "").strip(),
            sample_name=(raw.get("SampleName") or "").strip(),
            source_name=(raw.get("source") or "").strip(),
            platform=(raw.get("Platform") or "").strip().upper(),
            instrument=(raw.get("Model") or "").strip(),
            library_strategy=(raw.get("LibraryStrategy") or "").strip(),
            library_source=(raw.get("LibrarySource") or "").strip(),
            library_selection=(raw.get("LibrarySelection") or "").strip(),
            library_name=(raw.get("LibraryName") or "").strip(),
            layout=layout,
            spots=_integer(raw.get("spots")),
            bases=_integer(raw.get("bases")),
            average_bases_per_read=average_read,
            reported_bytes=_reported_bytes(raw.get("size_MB")),
        )
    return [
        returned.get(
            accession,
            RunMetadata(run_accession=accession, metadata_status="missing_runinfo"),
        )
        for accession in sorted(set(requested))
    ]


def parse_biosample_xml(text: str) -> dict[str, BioSampleMetadata]:
    """Normalize the BioSample attributes needed for the report."""
    try:
        root = ET.fromstring(text)
    except ET.ParseError as exc:
        raise ValueError(f"invalid BioSample XML: {exc}") from exc
    result: dict[str, BioSampleMetadata] = {}
    for sample in root.findall(".//BioSample"):
        accession = (sample.get("accession") or "").strip()
        if not accession:
            continue
        if accession in result:
            raise ValueError(f"duplicate BioSample record for {accession}")
        attributes: dict[str, str] = {}
        for attribute in sample.findall("./Attributes/Attribute"):
            name = (attribute.get("attribute_name") or "").strip().lower()
            value = (attribute.text or "").strip()
            if name and value and name not in attributes:
                attributes[name] = value
        source_name = attributes.get("source name", attributes.get("source_name", ""))
        sample_name = attributes.get("sample name", attributes.get("sample_name", ""))
        owner = sample.find("./Owner/Name")
        submitter = ""
        if owner is not None:
            submitter = (owner.get("abbreviation") or owner.text or "").strip()
        title = (sample.findtext("./Description/Title") or "").strip()
        status = "ok" if source_name or sample_name else "missing_attributes"
        result[accession] = BioSampleMetadata(
            accession=accession,
            source_name=source_name,
            sample_name=sample_name,
            submitter=submitter,
            submission_date=(sample.get("submission_date") or "").strip(),
            title=title,
            status=status,
        )
    return result


def enrich_with_biosamples(
    runs: Sequence[RunMetadata], biosamples: dict[str, BioSampleMetadata]
) -> list[RunMetadata]:
    """Add BioSample source/sample fields without losing RunInfo fallbacks."""
    enriched: list[RunMetadata] = []
    for run in runs:
        biosample = biosamples.get(run.biosample)
        if biosample is None:
            enriched.append(replace(run, biosample_status="missing_biosample"))
            continue
        enriched.append(
            replace(
                run,
                source_name=biosample.source_name or run.source_name,
                sample_name=biosample.sample_name or run.sample_name,
                submitter=biosample.submitter or run.submitter,
                biosample_status=biosample.status,
            )
        )
    return enriched


def _download(url: str, attempts: int = 4) -> str:
    request = Request(
        url,
        headers={
            "User-Agent": "dholab-experiment-32783/1.0 (densovirus SRA metadata)"
        },
    )
    last_error: Exception | None = None
    for attempt in range(attempts):
        try:
            with urlopen(request, timeout=120) as response:
                return response.read().decode("utf-8")
        except (HTTPError, URLError, TimeoutError) as exc:
            last_error = exc
            if attempt + 1 < attempts:
                time.sleep(2**attempt)
    raise RuntimeError(f"NCBI metadata retrieval failed after {attempts} attempts") from last_error


def _efetch_url(database: str, identifiers: Sequence[str], **extra: str) -> str:
    parameters = {
        "db": database,
        "id": ",".join(identifiers),
        "tool": "dholab_experiment_32783",
        **extra,
    }
    if email := os.environ.get("NCBI_EMAIL"):
        parameters["email"] = email
    if api_key := os.environ.get("NCBI_API_KEY"):
        parameters["api_key"] = api_key
    return f"{EFETCH_URL}?{urlencode(parameters)}"


def _biosample_esearch_url(accessions: Sequence[str]) -> str:
    parameters = {
        "db": "biosample",
        "term": " OR ".join(f"{accession}[Accession]" for accession in accessions),
        "retmax": str(len(accessions)),
        "retmode": "json",
        "tool": "dholab_experiment_32783",
    }
    if email := os.environ.get("NCBI_EMAIL"):
        parameters["email"] = email
    if api_key := os.environ.get("NCBI_API_KEY"):
        parameters["api_key"] = api_key
    return f"{ESEARCH_URL}?{urlencode(parameters)}"


def _batches(values: Sequence[str], batch_size: int) -> Iterable[tuple[int, list[str]]]:
    ordered = sorted(set(values))
    for offset in range(0, len(ordered), batch_size):
        yield offset // batch_size + 1, ordered[offset : offset + batch_size]


def fetch_runinfo(
    accessions: Sequence[str], cache_dir: Path, batch_size: int = 75
) -> list[RunMetadata]:
    """Fetch RunInfo in cached batches and preserve missing requested runs."""
    combined: dict[str, RunMetadata] = {}
    for batch_number, batch in _batches(accessions, batch_size):
        cache_path = cache_dir / f"runinfo-{batch_number:04d}.csv"
        if cache_path.exists():
            text = cache_path.read_text()
        else:
            text = _download(
                _efetch_url(
                    "sra", batch, rettype="runinfo", retmode="text"
                )
            )
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            cache_path.write_text(text)
            time.sleep(0.34)
        for row in parse_runinfo_csv(text, batch):
            combined[row.run_accession] = row
    return [combined[accession] for accession in sorted(set(accessions))]


def fetch_biosamples(
    accessions: Sequence[str], cache_dir: Path, batch_size: int = 75
) -> dict[str, BioSampleMetadata]:
    """Fetch BioSample XML in cached batches."""
    combined: dict[str, BioSampleMetadata] = {}
    for batch_number, batch in _batches(
        [value for value in accessions if value], batch_size
    ):
        search_cache = cache_dir / f"biosample-search-{batch_number:04d}.json"
        if search_cache.exists():
            search_text = search_cache.read_text()
        else:
            search_text = _download(_biosample_esearch_url(batch))
            search_cache.parent.mkdir(parents=True, exist_ok=True)
            search_cache.write_text(search_text)
            time.sleep(0.34)
        try:
            uids = json.loads(search_text)["esearchresult"]["idlist"]
        except (json.JSONDecodeError, KeyError, TypeError) as exc:
            raise ValueError(f"invalid BioSample esearch response in batch {batch_number}") from exc
        if not uids:
            continue
        fetch_cache = cache_dir / f"biosample-fetch-{batch_number:04d}.xml"
        if fetch_cache.exists():
            text = fetch_cache.read_text()
        else:
            text = _download(_efetch_url("biosample", uids, retmode="xml"))
            fetch_cache.write_text(text)
            time.sleep(0.34)
        for accession, metadata in parse_biosample_xml(text).items():
            if accession in combined:
                raise ValueError(f"duplicate BioSample across batches: {accession}")
            combined[accession] = metadata
    return combined


def write_run_metadata(rows: Sequence[RunMetadata], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=RUN_METADATA_FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)


def read_run_metadata(path: Path) -> list[RunMetadata]:
    rows: list[RunMetadata] = []
    with path.open(newline="") as handle:
        for raw in csv.DictReader(handle, delimiter="\t"):
            converted: dict[str, object] = dict(raw)
            for field in ("spots", "bases", "reported_bytes"):
                converted[field] = _integer(raw.get(field))
            converted["average_bases_per_read"] = (
                float(raw["average_bases_per_read"])
                if raw.get("average_bases_per_read")
                else None
            )
            rows.append(RunMetadata(**converted))
    return rows


def write_biosample_metadata(
    rows: dict[str, BioSampleMetadata], path: Path
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=BIOSAMPLE_FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(asdict(rows[key]) for key in sorted(rows))
