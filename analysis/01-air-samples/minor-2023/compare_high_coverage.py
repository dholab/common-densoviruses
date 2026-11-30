"""Compare reference-projected nucleotides for >=90% Minor runs and school samples."""
import csv
import itertools
from pathlib import Path
import platform
import sys
import time

from report import file_record, read_rows, write_json, write_rows

started = time.monotonic()
data = Path("docs/07-minor-air/data")
sequences = data / "sequences"
inputs = [Path(__file__), Path(__file__).with_name("report.py"), data/"runs.tsv", sequences/"reference-projected.fasta"]
runs = read_rows(inputs[2])
selected = [r["run"] for r in runs if r["sample_type"]=="air" and r["result"]=="reported match"
            and 100*int(r["covered_bases"])/int(r["reference_bases"])>=90]
records = {}
for line in inputs[3].read_text().splitlines():
    if line.startswith(">"):
        name = line[1:]
        records[name] = ""
    else:
        records[name] += line.strip()
schools = [name for name in records if "school" in name]
names = selected + schools
assert len(selected)==6 and len(schools)==7
assert {len(records[name]) for name in names}=={4678}
rows = []
lookup = {}
for a,b in itertools.combinations(names,2):
    callable_pairs = [(x,y) for x,y in zip(records[a],records[b]) if x in "ACGT" and y in "ACGT"]
    identical = sum(x==y for x,y in callable_pairs)
    row = {"sample_a":a,"sample_b":b,"comparable_positions":len(callable_pairs),
           "identical_positions":identical,"differences":len(callable_pairs)-identical,
           "identity_pct":f"{100*identical/len(callable_pairs):.4f}"}
    rows.append(row)
    lookup[a,b] = lookup[b,a] = row
outputs = [sequences/name for name in ("high-coverage-nucleotide-pairs.tsv","high-coverage-identity-matrix.tsv","high-coverage-comparisons.md")]
write_rows(outputs[0],list(rows[0]),rows)
with outputs[1].open("w") as file:
    writer = csv.writer(file,delimiter="\t",lineterminator="\n")
    writer.writerow(["sample",*names])
    for a in names:
        writer.writerow([a,*["100.0000" if a==b else lookup[a,b]["identity_pct"] for b in names]])
text = [
    "# Nucleotide comparisons for Minor runs with at least 90% reference coverage",
    "",
    "Six Minor runs pass the threshold based on EsViritu covered bases divided by 4,678. These represent six distinct BioSamples. The comparison includes all seven September 2025 school consensuses. Identities use jointly callable A/C/G/T positions in the existing reference projections. Gaps and ambiguities are excluded, and inserted bases are summarized separately in projection-summary.tsv.",
    "",
    "The long table contains all 78 pairwise comparisons among these 13 sequences, including 15 within Minor, 42 between Minor and school samples, and 21 within the school samples. Callable denominators and difference counts accompany each identity. Matrix diagonal values indicate self-identity.",
    "",
    "| Minor run | Reference coverage (%) | Identity to September 2025 school samples (%) |",
    "| --- | --- | --- |",
]
for a in selected:
    breadth=next(r["reference_covered_pct"] for r in runs if r["run"]==a)
    values=[float(lookup[a,b]["identity_pct"]) for b in schools]
    text.append(f"| {a} | {breadth} | {min(values):.2f}–{max(values):.2f} |")
outputs[2].write_text("\n".join(text)+"\n")
write_json(sequences/"high-coverage.lungfish-provenance.json",{
    "workflowName":"High coverage Minor and school nucleotide comparison","workflowVersion":"1.0",
    "argv":["python3",*sys.argv],"options":{"minimumReferenceCoveragePct":90,"referenceLength":4678,
    "selection":"air runs only, exact covered-base fraction","comparison":"jointly callable reference ACGT positions"},
    "runtimeIdentity":{"python":platform.python_version()},"exitStatus":0,"stderr":"",
    "wallTimeSeconds":time.monotonic()-started,
    "inputs":[file_record(path) for path in inputs],"outputs":[file_record(path) for path in outputs]})
cross=[float(lookup[a,b]["identity_pct"]) for a in selected for b in schools]
within=[float(lookup[a,b]["identity_pct"]) for a,b in itertools.combinations(selected,2)]
print("Minor within",min(within),max(within),"Minor vs school",min(cross),max(cross))
print(outputs[2].read_text())
