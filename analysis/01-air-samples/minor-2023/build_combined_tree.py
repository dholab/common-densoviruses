"""Infer and render a combined Minor / September 2025 air-sample phylogeny."""
from datetime import datetime, timezone
from pathlib import Path
import os
import platform
import subprocess
import sys
import time
from xml.etree import ElementTree

import Bio
from Bio import Phylo, SeqIO
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from report import file_record, read_rows, write_json

started = time.monotonic()
data = Path("docs/07-minor-air/data")
out = data / "combined-tree"
out.mkdir(exist_ok=True)
source = data / "sequences/consensus-and-school.fasta"
runs = data / "runs.tsv"
records = {record.id: record for record in SeqIO.parse(source, "fasta")}
minor = [row["run"] for row in read_rows(runs)
         if row["sample_type"] == "air" and row["result"] == "reported match"
         and int(row["covered_bases"]) / int(row["reference_bases"]) >= 0.9]
schools = [name for name in records if "school" in name]
names = ["HuCSFDV1_reference", *minor, *schools]
assert len(minor) == 6 and len(schools) == 7
fasta = out / "combined.fasta"
alignment = out / "combined.aln.fasta"
prefix = out / "combined"
steps = []
status = 1
versions = {}
def run(argv, stdout_path=None, env=None):
    before = time.monotonic()
    result = subprocess.run(argv, capture_output=True, env=env)
    steps.append({"argv":argv,"exitStatus":result.returncode,
                  "wallTimeSeconds":time.monotonic()-before,
                  "stderr":result.stderr.decode(errors="replace")})
    if stdout_path:
        stdout_path.write_bytes(result.stdout)
    result.check_returncode()
    return result.stdout.decode(errors="replace")

try:
    SeqIO.write([records[name] for name in names], fasta, "fasta")
    versions = {"mafft":run(["mafft","--version"]), "iqtree":run(["iqtree","--version"])}
    # MAFFT writes its own version to stderr.
    versions["mafft"] = steps[0]["stderr"].strip()
    environment = dict(os.environ)
    environment["MAFFT_PROGRESSFILE"] = str(out.resolve() / "mafft.progress.log")
    run(["mafft","--auto","--thread","1",str(fasta)], alignment, environment)
    run(["iqtree","-s",str(alignment),"-m","GTR+G","-B","1000",
         "-o","HuCSFDV1_reference","--prefix",str(prefix),"-T","1",
         "--seed","288239","-redo"])
    tree = Phylo.read(str(prefix)+".contree", "newick")
    tree.root_with_outgroup("HuCSFDV1_reference")
    tree.ladderize()
    colors = {"Minor 2021–2022":"#a35220","September 2025":"#236783","Reference":"#4c4c4c"}
    labels = {}
    metadata = {row["run"]:row for row in read_rows(runs)}
    for name in names:
        if name in minor:
            labels[name] = f"{name} · {metadata[name]['library']}"
        elif name in schools:
            labels[name] = name.removesuffix("-consensus")
        else:
            labels[name] = "HuCSFDV1 reference (NC_076998.1)"
    label_colors = {labels[name]:colors["Minor 2021–2022" if name in minor else "September 2025" if name in schools else "Reference"] for name in names}
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"svg.fonttype":"none"})
    figure, axis = plt.subplots(figsize=(14,7))
    Phylo.draw(tree, axes=axis, do_show=False,
               label_func=lambda node:labels.get(node.name) if node.is_terminal() else None,
               label_colors=label_colors,
               branch_labels=lambda node: str(int(node.confidence)) if node.confidence is not None else None,
               show_confidence=False)
    depth = max(tree.depths().values())
    axis.set_xlim(-depth*0.03,depth*2.3)
    axis.set_ylabel("")
    axis.set_yticks([])
    axis.set_xlabel("Substitutions per site")
    axis.spines[["left","top","right"]].set_visible(False)
    axis.set_title("HuCSFDV1-like sequences from Minor et al. and September 2025 school air samples",loc="left",pad=20)
    axis.legend(handles=[Line2D([0],[0],color=color,lw=3,label=group) for group,color in colors.items()],
                loc="lower right",frameon=False)
    figure.tight_layout()
    figure.savefig(out/"combined-tree.svg",transparent=True,metadata={"Date":None})
    # Match the manuscript publisher's numeric canvas and removable background contract.
    svg = ElementTree.parse(out/"combined-tree.svg")
    root = svg.getroot()
    _, _, width, height = root.attrib["viewBox"].split()
    root.set("width", width)
    root.set("height", height)
    root.insert(0, ElementTree.Element("{http://www.w3.org/2000/svg}rect",
                                     x="0", y="0", width=width, height=height, fill="white"))
    ElementTree.register_namespace("", "http://www.w3.org/2000/svg")
    svg.write(out/"combined-tree.svg", encoding="unicode")
    figure.savefig(out/"combined-tree.png",dpi=150,facecolor="white")
    plt.close(figure)
    status = 0
finally:
    outputs = [path for path in sorted(out.iterdir()) if path.name != "tree.lungfish-provenance.json" and path.is_file()]
    write_json(out/"tree.lungfish-provenance.json",{
        "workflowName":"Combined air sample phylogeny","workflowVersion":"1.0",
        "argv":[sys.executable,*sys.argv],"options":{"minimumMinorBreadthPct":90,"model":"GTR+G",
        "ultrafastBootstrapReplicates":1000,"seed":288239,"threads":1,"root":"HuCSFDV1_reference"},
        "runtimeIdentity":{"python":platform.python_version(),"biopython":Bio.__version__,"matplotlib":matplotlib.__version__,"tools":versions},
        "steps":steps,"exitStatus":status,"wallTimeSeconds":time.monotonic()-started,
        "createdAt":datetime.now(timezone.utc).isoformat(),
        "inputs":[file_record(path) for path in [Path(__file__),Path(__file__).with_name("report.py"),source,runs]],
        "outputs":[file_record(path) for path in outputs]})
