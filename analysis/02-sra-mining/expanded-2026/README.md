# Expanded five-reference SRA mining (experiment 32783)

This directory preserves the reproducible, Git-sized record of the expanded SRA analysis. Rayan Chikhi supplied a Logan search against five human- or human-environment-associated densovirus sequences: `NC_076998.1`, `PQ335166.1`, `OQ835745.1`, `MN968058.1`, and `MN687954.1`. Logan was used to discover candidates; every qualifying public run was subsequently downloaded in full and remapped independently.

The prespecified discovery threshold of at least 200 aligned bases and MAPQ at least 20 selected 1,151 unique runs. Complete-read remapping produced 1,147 mapped-template results and four validated zero-hit outcomes. A bounded 125-run follow-up then added competitive densovirus and marker mapping, duplicate collapse, coverage and divergence analysis, project context, reference-source controls, and a no-input control. It produced 118 validated transactions; five runs reached the 24-hour execution limit and two expected run packages were absent. These seven runs remain unresolved rather than negative.

## What is included

[`experiment-32783/`](experiment-32783/) is a source snapshot containing the experiment narrative, decisions, the checksum-frozen original Logan SAM result, manifests, input and reference identities, executable scripts, container and pixi definitions, tests, compact result tables, and verification record. The snapshot intentionally excludes raw SRA/FASTQ data, runtime images, databases, caches, scheduler logs, and BAM/BAI payloads.

Start with:

- the [completion summary](experiment-32783/COMPLETION_SUMMARY.md) for the lay and scientific conclusions;
- the [main experiment record](experiment-32783/32783.md) for the full analysis history;
- the [strong-signal follow-up](experiment-32783/analyses/strong-densovirus-follow-up/README.md) for the 125-run campaign;
- the [verification record](experiment-32783/VERIFICATION.md) for tests, checksums, and remote-deposit evidence; and
- the [decision ledger](experiment-32783/DECISIONS.md) for stopping rules and interpretation boundaries.

## Reproducing or auditing the analysis

From `experiment-32783/`, create the pinned environment with pixi and run `pixi run test`. The frozen manifests identify every public SRA input, and the provenance and reference locks identify the Logan source, competitive panel, databases, containers, and method versions. The scripts and campaign snapshots reconstruct the CHTC execution and reconciliation steps; compact tables under `results/` are the authoritative indexes to the retained evidence.

Mapped-only BAM/BAI files from the validated follow-up transactions are too large for Git and are deposited, with per-object SHA-256 verification, in the [LabKey experiment 32783 file archive](https://dholk.primate.wisc.edu/dho/experiments/32783/project-begin.view). Raw SRA and FASTQ inputs are not retained because they remain publicly recoverable by accession. Use the supplemental manifest and verified ledger in the experiment snapshot to match a run to its LabKey object before reanalysis.

## Interpretation boundary

The expanded search demonstrates recurring densovirus sequence associations, not productive infection. Broad support also occurs in arthropod, environmental, and assay-control material; one no-input control contains densovirus background; two mouse-cell results are linked to that control; and 37 plasma-extracellular-vesicle runs share a restricted reference region. Host or disease claims require study-specific controls and direct evidence of replication, tropism, or immune engagement.
