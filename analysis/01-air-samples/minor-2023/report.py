"""Publish the Minor air reanalysis from EsViritu reporting tables."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import platform
import shlex
import sys
import time

REFERENCE = "NC_076998.1"
LENGTH = 4678
LEAD = "SRR24010792"
MISSING = "NA"
VERSION = "1.0"
RUNINFO = "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA950127"
SUMMARY = ("sample_id", "status", "read_count", "covered_bases", "consensus_ref_identity")
WINDOW = ("sample_id", "window_index", "window_start", "window_end", "average_coverage")


def read_rows(path, delimiter="\t"):
    with path.open(newline="") as file:
        return list(csv.DictReader(file, delimiter=delimiter))


def write_rows(path, fields, rows):
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def file_record(path):
    try:
        name = str(path.resolve().relative_to(Path.cwd()))
    except ValueError:
        name = str(path.resolve())
    with path.open("rb") as file:
        return {"path": name, "sizeBytes": path.stat().st_size, "sha256": hashlib.file_digest(file, "sha256").hexdigest()}


def snapshot(batch, data):
    batch_summary = batch / "esviritu-batch-summary.tsv"
    source_provenance = batch / ".lungfish-provenance.json"
    inputs = [batch_summary, source_provenance]
    tool_metadata = {}
    summary_rows, windows = [], []
    for run in read_rows(batch_summary):
        accession = run["sample_id"]
        folder = batch / accession
        info = folder / f"{accession}.detected_virus.info.tsv"
        coverage = folder / f"{accession}.virus_coverage_windows.tsv"
        sidecar = folder / ".lungfish-provenance.json"
        inputs.extend((info, coverage, sidecar))
        metadata = json.loads(sidecar.read_text())
        tool_metadata[accession] = {
            key: metadata[key] for key in (
                "toolName", "toolVersion", "workflowName", "workflowVersion",
                "runtimeIdentity", "exitStatus", "wallTimeSeconds",
            )
        }
        hits = [row for row in read_rows(info) if row["Accession"] == REFERENCE]
        if len(hits) > 1 or any(int(row["Length"]) != LENGTH for row in hits):
            raise ValueError(f"Unexpected {REFERENCE} result in {info}")
        row = hits[0] if hits else {}
        summary_rows.append({
            "sample_id": accession, "status": run["status"],
            **{key: row.get(key, MISSING) for key in SUMMARY[2:]},
        })
        for window in read_rows(coverage):
            if window["Accession"] == REFERENCE and hits:
                windows.append({"sample_id": accession, **{key: window[key] for key in WINDOW[1:]}})

    outputs = [data / name for name in ("esviritu-summary.tsv", "esviritu-windows.tsv", "esviritu-run-metadata.json")]
    write_rows(outputs[0], SUMMARY, summary_rows)
    write_rows(outputs[1], WINDOW, windows)
    write_json(outputs[2], tool_metadata)
    return inputs, outputs


def plot(path, windows):
    left, right, top, bottom = 74, 866, 48, 254
    maximum = max(value for _, _, value in windows)
    tick = 100 * max(1, math.ceil(maximum / 800))
    limit = math.ceil(maximum / tick) * tick

    def x(position):
        return left + position / LENGTH * (right - left)

    def y(depth):
        return bottom - depth / limit * (bottom - top)

    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 310" role="img" aria-labelledby="title desc">',
        f'<title id="title">Reference coverage in {LEAD}</title>',
        '<desc id="desc">EsViritu mean read depth by genomic window across the HuCSFDV1 reference.</desc>',
        '<rect width="900" height="310" fill="white"/>',
        '<g font-family="system-ui, sans-serif" font-size="12" fill="#253645">',
        f'<text x="{left}" y="26" font-size="18" font-weight="600">{LEAD} · mean read depth</text>',
    ]
    for depth in range(0, limit + 1, tick):
        vertical = y(depth)
        lines.extend((
            f'<line x1="{left}" x2="{right}" y1="{vertical:.2f}" y2="{vertical:.2f}" stroke="#dbe3ea"/>',
            f'<text x="{left-9}" y="{vertical+4:.2f}" text-anchor="end">{depth:,}</text>',
        ))
    for start, end, value in windows:
        lines.append(f'<rect x="{x(start):.2f}" y="{y(value):.2f}" width="{x(end)-x(start):.2f}" height="{bottom-y(value):.2f}" fill="#276787"/>')
    for position in (0, 1000, 2000, 3000, 4000, LENGTH):
        label = position or 1
        lines.append(f'<text x="{x(position):.2f}" y="{bottom+20}" text-anchor="middle">{label:,}</text>')
    lines.extend((
        f'<text x="{(left+right)/2}" y="{bottom+42}" text-anchor="middle">{REFERENCE} position (bp)</text>',
        '</g>', '</svg>',
    ))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def report(data):
    inputs = [data / name for name in ("sra-runinfo.csv", "esviritu-summary.tsv", "esviritu-windows.tsv")]
    metadata = {row["Run"]: row for row in read_rows(inputs[0], ",")}
    summaries = read_rows(inputs[1])
    if set(metadata) != {row["sample_id"] for row in summaries} or len(metadata) != len(summaries):
        raise ValueError("Batch runs and SRA metadata do not match")
    coverage = {}
    for row in read_rows(inputs[2]):
        coverage.setdefault(row["sample_id"], []).append((
            int(row["window_start"]), int(row["window_end"]), float(row["average_coverage"]),
        ))
    rows, tracks = [], []
    for summary in sorted(summaries, key=lambda row: row["sample_id"]):
        run = summary["sample_id"]
        details = metadata[run]
        bases = summary["covered_bases"]
        reported = bases != MISSING
        if summary["status"] != "ok" or reported != (run in coverage):
            raise ValueError(f"Inconsistent source records for {run}")
        rows.append({
            "run": run, "biosample": details["BioSample"], "experiment": details["Experiment"],
            "library": details["LibraryName"], "instrument": details["Model"],
            "sample_type": "no-template control" if details["LibraryName"].startswith("NTC_") else "air",
            "result": "reported match" if reported else "no reported match", "reported_reads": summary["read_count"],
            "covered_bases": bases, "reference_bases": LENGTH,
            "reference_covered_pct": f"{100 * int(bases) / LENGTH:.2f}" if reported else MISSING,
            "consensus_reference_identity_pct": f"{100 * float(summary['consensus_ref_identity']):.2f}" if reported else MISSING,
        })
    hits = sorted(
        (row for row in rows if row["run"] in coverage),
        key=lambda row: (row["sample_type"] != "air", -int(row["reported_reads"]), row["run"]),
    )
    outputs = [data / name for name in ("runs.tsv", "tracks.json", "coordinates.fa")] + [data.parent / "coverage.svg"]
    for row in hits:
        run = row["run"]
        windows = coverage[run]
        previous_end = 0
        for start, end, value in windows:
            if start != previous_end or not start < end <= LENGTH or not math.isfinite(value) or value < 0:
                raise ValueError(f"Invalid coverage window in {run}: {(start, end, value)}")
            previous_end = end
        if previous_end != LENGTH:
            raise ValueError(f"Coverage windows stop before the end of {run}")
        track = data / f"{run}.bedgraph"
        track.write_text("".join(f"{REFERENCE}\t{start}\t{end}\t{value}\n" for start, end, value in windows))
        outputs.append(track)
        tracks.append({"run": run, "type": row["sample_type"], "reads": int(row["reported_reads"])})
    write_rows(outputs[0], list(rows[0]), rows)
    write_json(outputs[1], tracks)
    outputs[2].write_text(f">{REFERENCE}\n" + "\n".join("N" * min(80, LENGTH - i) for i in range(0, LENGTH, 80)) + "\n")
    plot(outputs[3], coverage[LEAD])
    return inputs, outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("snapshot", "report"))
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--batch", type=Path)
    args = parser.parse_args()
    if (args.mode == "snapshot") != bool(args.batch):
        parser.error("--batch is required for snapshot mode only")
    started = datetime.now(timezone.utc)
    timer = time.monotonic()
    args.data.mkdir(parents=True, exist_ok=True)
    inputs, outputs = snapshot(args.batch, args.data) if args.batch else report(args.data)
    argv = ["python3", *sys.argv]
    write_json(args.data / f"{args.mode}.lungfish-provenance.json", {
        "workflowName": f"Minor air evidence {args.mode}", "workflowVersion": VERSION,
        "toolName": "Python", "toolVersion": platform.python_version(),
        "argv": argv, "reproducibleCommand": shlex.join(argv),
        "options": {"reference": REFERENCE, "referenceLength": LENGTH, "leadRun": LEAD, "sraRunInfo": RUNINFO},
        "runtimeIdentity": {"python": sys.executable, "platform": platform.platform()},
        "startedAt": started.isoformat(), "wallTimeSeconds": time.monotonic() - timer,
        "exitStatus": 0, "stderr": "",
        "inputs": [file_record(Path(__file__)), *(file_record(path) for path in inputs)],
        "outputs": [file_record(path) for path in outputs],
    })


if __name__ == "__main__":
    main()
