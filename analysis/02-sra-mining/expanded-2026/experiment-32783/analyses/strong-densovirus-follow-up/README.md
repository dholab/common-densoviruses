# Bounded strong-densovirus follow-up

## Question and scope

Which of the strongest signals from the 1,151-run five-reference screen remain informative after full-read competitive mapping, duplicate collapse, coverage and divergence analysis, project controls, and explicit contamination checks?

The frozen panel contains 125 SRA runs representing 83 sentinel runs and 42 project-context runs. It includes primary human and nonhuman mammal candidates, all selected context runs from four projects, six reference-source controls, arthropod and environmental comparators, assay controls, 37 plasma-extracellular-vesicle shared-region controls, and one no-input control. Runs and BioSamples are kept separate: multiple technical runs from the same BioSample do not count as independent hosts. The exact scope and rationale are in [`strong-densovirus-sentinel.tsv`](../../manifests/strong-densovirus-sentinel.tsv); complete project denominators are in [`strong-densovirus-project-runs.tsv`](../../manifests/strong-densovirus-project-runs.tsv).

## Method

Each selected public run was downloaded into execute-local scratch and mapped competitively against the five focal references, a broader Densovirinae panel, relevant endogenous-virus and host-marker sequences, and bounded adapter/vector markers. The workflow reports total and competitively assigned templates, coordinate-deduplicated candidate templates, focal and competitor counts, reference breadth at 1×/3×/10×, callable positions, consensus divergence, assembly support, and bounded contamination-marker evidence. Raw SRA and FASTQ files were removed after processing.

Transactions were published atomically with status, method, source-row, asset, checksum, BAM/index, coverage, consensus, assembly, contamination, and command records. The final validator checks checksums, BAM/index integrity, schemas, method fingerprints, frozen source identity, competitive-reference assets, and cross-file semantics. Large template tables are validated with bounded SQLite-backed state rather than loading them into memory.

The detailed design is in [`2026-11-03-strong-densovirus-follow-up-design.md`](../../docs/superpowers/specs/2026-11-03-strong-densovirus-follow-up-design.md), and operational commands are in the [runbook](../../core/RUNBOOK.md#bounded-strong-densovirus-follow-up).

## Campaign outcome

Cluster `615268` contained exactly 125 jobs. Of these, 118 completed successfully and published result transactions. Seven exceeded the 24-hour execution limit and remain held:

- `DRR812500` — mouse whole blood;
- `SRR30930627` — cassava discordant-host control;
- `SRR31502942`, `SRR31545523`, `SRR31545528`, and `SRR31545718` — breast-tissue cohort runs; and
- `SRR8478958` — CSF-lymphocyte transcription hypothesis.

These seven runs are unresolved, not negative. Five retain structurally valid `interrupted` transaction packages from earlier attempts, while two have no final result directory; none contributes biological metrics or candidate counts. Their unresolved state does not change project denominators and they are not used to calculate biological prevalence.

The 118 validated transactions received the following conservative labels:

| Evidence label | Runs | Meaning |
|---|---:|---|
| `host_associated_sequence_candidate` | 51 | Broad focal-reference support from multiple deduplicated templates; sample type and controls remain decisive. |
| `shared_region_pattern_requires_batch_explanation` | 37 | Recurrent restricted-coordinate signal in the plasma-EV project; batch, assay, reagent, or shared-sequence explanations are favored over 37 independent infections. |
| `low_or_narrow_support_sequence_signal` | 21 | Support is too sparse or localized for a genome-scale host-association candidate. |
| `source_reference_control_not_independent` | 6 | The run supplied a focal reference or belongs to its source project and cannot independently confirm it. |
| `negative_control_linked_sequence_background` | 2 | Exact fragments or near-identical callable sequence connect the run to the no-input control. |
| `negative_control_background` | 1 | The explicit no-input control itself contains densovirus support. |

The authoritative per-run labels and metrics are in [`run-summary.tsv`](../../results/strong-densovirus-follow-up/run-summary.tsv), with BioSample and project summaries beside it.

## Principal findings

### Broad signals occur in both biological candidates and controls

Eight validated primary-human runs crossed the broad-support gate, including modern plasma, primary TH1 cells, and breast-tissue libraries. Several nonhuman mammal libraries also had broad support, including mouse sperm, mouse neuronal and embryonic-stem-cell libraries, and bat-associated metagenomes. However, the same gate was crossed by arthropod, air, dust, and assay controls. Consequently, the label identifies a sequence-association candidate for study-specific review; it does not identify the replicating host and is not evidence of infection by itself.

### Plasma-EV recurrence is a shared-region phenomenon

All 37 selected plasma-extracellular-vesicle runs from `PRJNA1081457` preferentially cover a restricted region of `PQ335166.1`. Existing-BAM analysis found 339 bases shared by all 37 runs, with broader contiguous intervals shared by half to three-quarters of the cohort. Competitive remapping retained the restricted pattern rather than converting it into distributed whole-genome support. This is more consistent with a recurrent assay, batch, reagent, construct, or shared-sequence phenomenon than with 37 independent full-genome infections.

### The mouse embryonic-stem-cell project contains negative-control background

The no-input run `SRR1754708` contains a genuine densovirus mapping signal. Two biological runs, `SRR1754483` and `SRR1754639`, share exact fragments or near-identical callable sequence with that control and are therefore labeled negative-control-linked background. Other runs in the same project retain broad or narrow sequence-association labels, but the positive blank prevents a simple infection interpretation for the project.

### Reference-source runs are provenance controls

Six runs associated with construction of `NC_076998.1`, `OQ835745.1`, or `MN968058.1` are retained to validate the workflow and reference behavior. They are explicitly labeled non-independent and are excluded from claims of independent confirmation.

## Interpretation limits

Competitive mapping, high breadth, duplicate-collapsed molecule support, consensus divergence, and assembly support can reject many simple false positives, but they cannot demonstrate productive infection. The bounded marker panel is not a complete host classifier, and absence of a marker does not exclude contamination. Environmental carriage, dietary material, reagent or vector sequence, index hopping, cross-library transfer, endogenous viral elements, and unrepresented competitors remain possible depending on the study.

Project-level fractions are not prevalence estimates unless every run in the frozen denominator was processed and controls were interpretable. The seven time-limit holds remain explicit unresolved observations. Any future biological claim should return to the mapped-only BAM/BAI evidence and original project metadata rather than relying only on the compact labels.

## Reproducibility outputs

- [Run-level reconciliation](../../results/strong-densovirus-follow-up/run-summary.tsv)
- [BioSample-level summary](../../results/strong-densovirus-follow-up/biosample-summary.tsv)
- [Project-level summary](../../results/strong-densovirus-follow-up/project-summary.tsv)
- [Interpretation table](../../results/strong-densovirus-follow-up/candidate-interpretation.tsv)
- [Original-BAM metrics](../../results/strong-densovirus-follow-up/existing-bam-metrics.tsv)
- [Shared coverage](../../results/strong-densovirus-follow-up/shared-coverage.tsv)
- [Exact fragment sharing](../../results/strong-densovirus-follow-up/exact-fragment-sharing.tsv)
- [Consensus divergence](../../results/strong-densovirus-follow-up/consensus-divergence.tsv)
- [Campaign snapshot](../../campaigns/strong-densovirus-production-with-blood-stream-v3/)
- [Reference and asset lock](../../provenance/strong-densovirus-reference-lock.json)

Mapped-only BAM/BAI files and their transaction records are retained under `/staging/groups/oconnor_group/32783/strong-densovirus-follow-up/runs` and mirrored to LabKey by explicit checksum manifest. SRA and FASTQ intermediates are not retained.
