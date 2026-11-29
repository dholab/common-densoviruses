"""Export original target mappings, consensuses and reference-anchored comparisons."""
import csv
import itertools
import json
from pathlib import Path
import platform
import subprocess
import sys
import time
from datetime import datetime, timezone
from Bio import SeqIO, Align
from Bio.Seq import Seq
import Bio
from report import file_record, write_json

start = time.monotonic()
batch = Path(sys.argv[1])
data = Path("docs/07-minor-air/data")
out = data / "sequences"
out.mkdir(exist_ok=True)
bamdir = data / "bam"
inputs = [Path(__file__), Path(__file__).with_name("report.py")]
outputs, steps = [], []
def run(argv):
    result = subprocess.run(argv, capture_output=True)
    steps.append({"argv": argv, "exitStatus": result.returncode, "stderr": result.stderr.decode(errors="replace")})
    result.check_returncode()
    return result.stdout

reference = Path("data/reference/NC_076998.fasta")
gff = Path("data/reference/NC_076998.gff")
inputs.extend([reference, gff])
ref_record = next(SeqIO.parse(reference, "fasta"))
ref = str(ref_record.seq).upper()
records = {"HuCSFDV1_reference": ref}
for folder in sorted(batch.glob("SRR*")):
    source = folder / f"{folder.name}_final_consensus.fasta"
    inputs.append(source)
    hits = [r for r in SeqIO.parse(source, "fasta") if r.id.startswith("NC_076998.1_")]
    if not hits:
        continue
    assert len(hits) == 1
    records[folder.name] = str(hits[0].seq).upper()
    bam = folder / "bams" / f"{folder.name}.third.filt.sorted.bam"
    inputs.extend([bam, bam.with_suffix(".bam.bai"), folder / ".lungfish-provenance.json"])
    target = bamdir / f"{folder.name}.bam"
    run(["samtools", "view", "--no-PG", "-b", "-o", str(target), str(bam), "NC_076998.1"])
    run(["samtools", "index", str(target)])
    run(["samtools", "quickcheck", str(target)])
    outputs.extend([target, target.with_suffix(".bam.bai")])
    provenance = data / f"{folder.name}.esviritu-provenance.json"
    provenance.write_bytes((folder / ".lungfish-provenance.json").read_bytes())
    outputs.append(provenance)
for path in sorted(Path("analysis/01-air-samples/vsp/consensus").glob("*.fasta")):
    inputs.append(path)
    records[path.stem] = str(next(SeqIO.parse(path,"fasta")).seq).upper()

def fasta(path, sequences):
    path.write_text("".join(f">{name}\n" + "\n".join(seq[i:i+80] for i in range(0,len(seq),80)) + "\n" for name,seq in sequences.items()))
    outputs.append(path)

fasta(out / "consensus-and-school.fasta", records)
fasta(data / "reference.fasta", {"NC_076998.1": ref})
# Align each consensus to the reference using explicit global alignment scores.
aligner = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-1, open_gap_score=-5, extend_gap_score=-0.5)
projected = {}
projection_rows = []
for name, seq in records.items():
    alignment = aligner.align(ref,seq)[0]
    anchored = ["-"] * len(ref)
    insertions = 0
    for i in range(alignment.coordinates.shape[1]-1):
        a,b = alignment.coordinates[:,i]
        c,d = alignment.coordinates[:,i+1]
        if c>a and d>b:
            anchored[a:c] = seq[b:d]
        elif d>b:
            insertions += int(d-b)
    projected[name] = "".join(anchored)
    projection_rows.append({"sample":name,"sequence_length":len(seq),"inserted_bases_relative_to_reference":insertions})
fasta(out / "reference-projected.fasta",projected)

cds = {}
for line in gff.read_text().splitlines():
    fields=line.split("\t")
    if len(fields)==9 and fields[2]=="CDS":
        assert fields[6]=="+" and fields[7]=="0"
        name=fields[8].split("Name=")[1].split(";")[0].replace(" CDS","")
        cds.setdefault(name,[]).append((int(fields[3])-1,int(fields[4])))
proteins={}
for gene, intervals in cds.items():
    for name, seq in projected.items():
        coding="".join(seq[a:b] for a,b in sorted(intervals))
        assert len(coding)%3==0
        amino="".join(str(Seq(coding[i:i+3]).translate()) if set(coding[i:i+3])<=set("ACGT") else "X" for i in range(0,len(coding),3))
        proteins[(gene,name)] = amino
fasta(out / "reference-anchored-proteins.fasta",{f"{name}|{gene.replace(' ','_')}":aa for (gene,name),aa in proteins.items()})

def compare(sequences, alphabet, kind):
    rows=[]
    for a,b in itertools.combinations(sequences,2):
        pairs=[(x,y) for x,y in zip(sequences[a],sequences[b]) if x in alphabet and y in alphabet]
        same=sum(x==y for x,y in pairs)
        rows.append({"comparison":kind,"sample_a":a,"sample_b":b,"comparable_positions":len(pairs),"identical_positions":same,"differences":len(pairs)-same,"identity_pct":f"{100*same/len(pairs):.4f}" if pairs else "NA"})
    return rows
rows=compare(projected,set("ACGT"),"nucleotide")
for gene in cds:
    rows.extend(compare({name:proteins[gene,name] for name in records},set("ACDEFGHIKLMNPQRSTVWY*"),gene))
for name,rows_here in [("pairwise-comparisons.tsv",rows),("projection-summary.tsv",projection_rows)]:
    path=out/name
    with path.open("w") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows_here[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader(); writer.writerows(rows_here)
    outputs.append(path)
write_json(out/"publish.lungfish-provenance.json",{
    "workflowName":"Minor target mapping and sequence publication","workflowVersion":"1.0",
    "argv":[sys.executable,*sys.argv],"runtimeIdentity":{"python":platform.python_version(),"biopython":Bio.__version__,"samtools":run(["samtools","--version"]).decode(errors="replace")},
    "options":{"reference":"NC_076998.1","alignmentMode":"global","match":2,"mismatch":-1,"gapOpen":-5,"gapExtend":-0.5,"translationTable":1,"comparison":"reference coordinates, jointly callable positions","bamFilter":"target reference only, all original alignment fields retained"},
    "steps":steps,"exitStatus":0,"wallTimeSeconds":time.monotonic()-start,"createdAt":datetime.now(timezone.utc).isoformat(),
    "inputs":[file_record(p) for p in inputs],"outputs":[file_record(p) for p in outputs]})
