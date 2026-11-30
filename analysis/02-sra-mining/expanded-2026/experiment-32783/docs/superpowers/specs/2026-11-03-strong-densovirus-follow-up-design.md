# Strong densovirus follow-up design

## Intent

Reopen experiment 32783 to identify which strong minimap2 signals can inform whether HuCSF-DV1-like and related densoviruses are associated with humans or other mammals, while actively testing gross insect contamination, environmental carriage, index hopping, reagent/vector contamination, and conserved-region cross-mapping. The primary hypothesis is frequent human association; nonhuman mammal, arthropod, plant, air, dust, and blank libraries provide host-range and contamination contrasts.

## Goals

- Rank evidence by BioSample, reference breadth, independent molecules, sequence divergence, biological material, and project replication rather than raw read count.
- Examine a bounded sentinel panel spanning primary human material, nonhuman mammals, source/reference controls, arthropods, environmental samples, plants, and explicit blanks.
- Obtain complete project denominators and controls for `PRJNA1190437`, `PRJNA912732`, `PRJNA272507`, and `PRJNA625732`; Logan-qualified runs alone cannot estimate prevalence.
- Remap selected full read sets competitively against the five original references, a broader Densovirinae panel, relevant host/insect sequences, endogenous viral elements where available, and common vector/adapter contaminants.
- Measure coverage uniformity, duplicate collapse, exact fragment sharing, consensus divergence, paired-read behavior, assembly support, and co-occurring arthropod material.
- Preserve compact results and interpretation in Git and large mapped evidence in staging and LabKey without retaining SRA/FASTQ intermediates.

## Non-goals

- Mapping alone will not be called proof of productive infection.
- The 1,151 Logan-qualified runs will not be treated as a prevalence denominator.
- Multiple runs from one BioSample will not be counted as independent hosts.
- Source datasets used to construct a GenBank reference will not be presented as independent confirmation of that reference.
- A complete competitive remap of all 1,151 runs is not authorized by this phase.

## Approaches considered

1. **Rank only by existing template counts.** Rejected because several very large signals cover only 8–25% of a reference.
2. **Immediately reprocess all 1,151 runs.** Rejected because it is expensive, mixes heterogeneous assays, and would amplify interpretation problems before the strongest controls are understood.
3. **Staged sentinel and project-control analysis.** Selected. First quantify the existing BAM evidence, then competitively remap a bounded panel plus complete runs from four high-value projects, and escalate only signals that survive the forensic gates.

## Sentinel sets

### Primary human and mechanistic candidates

- `SRR22753756`: modern human plasma, broad NC_076998 signal.
- `PRJNA1190437`: breast-tissue cohort, led by `SRR31545448`, `SRR31503065`, and `SRR31545523`; analyze all project runs and controls.
- `SRR11392655`: primary TH1 cells.
- `SRR8478958`: CSF lymphocytes; narrow NS3-region RNA signal is treated as a transcription hypothesis rather than failed whole-genome breadth.
- `SRR12819130` and `SRR12819131`: one OCI-AML3 BioSample with reproducible PQ335166 signal.
- `PRJNA1081457`: plasma-EV shared-region control cohort, not a presumed set of 37 infections.
- `PRJNA1188190`: U172471 as the informative second plasma donor and U172329 as reference-source provenance control.
- `PRJNA322666`: original HuCSF-DV1 source-linked CSF controls.

### Nonhuman mammal candidates

- `DRR812500`: primary mouse whole blood.
- `PRJNA625732`: neuronal cohort, led by `SRR11556555`.
- `SRR24793411`: mouse sperm.
- `SRR27876286`: mouse ganglionic eminence.
- `PRJNA272507`: mouse ES-cell cohort, including `SRR1754483`, `SRR1754639`, and no-input control `SRR1754708`.
- `SRR13494437`: broad bat-metagenome PQ335166 signal.

### Arthropod, environmental, and discordant controls

- `SRR28572122`: spider silk glands with full PQ335166 breadth.
- `SRR26324927`: ant metagenome with full OQ835745 breadth.
- Dorylus and Stegodyphus representatives with high-count partial breadth.
- `SRR24010792`, `ERR13366412`, and `SRR30615066`: air/dust full-genome comparators.
- `SRR30930627`: cassava with a technically strong but biologically discordant NC_076998 signal.
- `SRR25288724`: high-count, narrow-breadth bat control.

## Evidence model

For each run and BioSample, report:

- distinct templates and primary MAPQ-filtered records;
- reference breadth at at least 1×, 3×, and 10×, mean/median depth, and coverage intervals;
- coordinate/start-end/orientation duplicate collapse and exact fragment sharing;
- consensus callable positions, divergence from reference, and pairwise divergence;
- competitive reference assignment and ambiguity;
- proper-pair fraction, insert sizes, mate assignments, clipping, and host/vector junction hypotheses where applicable;
- assembly contigs, ORF architecture, termini/ITR support, and read-pair coherence;
- total-read mammalian, arthropod, mitochondrial/COI, dicistrovirus, and environmental fractions;
- project, BioSample, library, instrument/lane/batch, and negative-control context.

Sequence divergence is a primary discriminator: reproducible sample-specific variants across independent molecules and preparations weigh against a single identical contaminant, while exact rare fragments shared with a blank or dominant library weigh for carryover. Diversity alone does not prove infection.

## Existing forensic findings to preserve

- In `PRJNA1081457`, all 37 Logan-qualified runs cover 339 common bases; at least 75% cover the contiguous interval `PQ335166.1:4156–5079`, and at least half cover `4156–5391`. The median pairwise covered-coordinate Jaccard is approximately 0.80. This is a shared-region phenomenon.
- In no-input `SRR1754708`, 221 primary MAPQ≥20 NC_076998 reads cover 74.4% at ≥1×, 48.0% at ≥3×, and 6.3% at ≥10×. About 70% of unique coordinate+CIGAR+sequence molecules are exact matches to `SRR1754483`, strongly motivating carryover/index-hopping analysis.
- Preliminary coordinate-based consensuses from broad signals differ from their nominated references and from one another, commonly by roughly 0.5–2%; these values must be repeated after duplicate collapse and competitive mapping.

## Outputs

- `manifests/strong-densovirus-sentinel.tsv`: frozen sentinel selection and rationale.
- `manifests/strong-densovirus-project-runs.tsv`: complete run denominators for the four selected BioProjects.
- `results/strong-densovirus-follow-up/`: compact BAM metrics, shared-region, blank-sharing, consensus-divergence, competitive-mapping, assembly, and project-prevalence tables.
- `analyses/strong-densovirus-follow-up/README.md`: question, methods, decisions, results, interpretation limits, and next gates.
- Updated analysis index, main experiment overview, status, verification, archive, and decision ledger.
- Mapped/assembly evidence packages under `/staging/groups/oconnor_group/32783/strong-densovirus-follow-up`, mirrored to LabKey by checksum manifest.

## Constraints

- Work directly on `master` as previously authorized, but stage and commit only explicit experiment-32783 paths.
- Do not modify Claude work from 2026-11-01 or 2026-11-02, including the protected reconcile files and experiment 32740.
- Do not commit BAM, FASTQ, SRA, SIF, database, tar, or other large binary artifacts.
- Downloaded SRA/FASTQ data must remain execute-local and be deleted after validated outputs commit.
- Use reproducible Apptainer/pixi environments and fail-closed transaction records.

## Acceptance criteria

- The two user-raised questions—shared plasma-EV region and quantitative no-input evidence—are answered in machine-readable outputs and prose.
- Sentinel and full-project scopes are frozen with BioSample-level identities and complete project denominators.
- Every selected run receives the same competitive, deduplication, divergence, assembly, and contamination metrics or an explicit validated reason it cannot.
- Conclusions distinguish infection, host association, environmental carriage, laboratory contamination, reference-source circularity, and unresolved evidence.
- Tests, links, checksums, Git-size/suffix audits, staging reconciliation, and LabKey remote verification all pass.
