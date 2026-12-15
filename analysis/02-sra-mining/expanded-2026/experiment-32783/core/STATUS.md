# Campaign status

Scientific snapshot updated 2026-11-29. Scientific interpretation is in [32783.md](../32783.md); regeneration procedures are in [RUNBOOK.md](RUNBOOK.md).

## Densovirus discovery and remapping — complete

- Frozen Logan-qualified scope: 1,151 SRA runs across five densovirus references.
- Reconciled result transactions: 1,151/1,151.
- Outcomes: 1,147 runs with mapped templates and four valid zero-hit runs.
- Retained evidence: mapped-only BAM, index, checksum, metrics, and status under `/staging/groups/oconnor_group/32783`; full SRA and FASTQ intermediates were removed.

## Priority ancient samples — complete

- Full-read densovirus remapping: `ERR13760299` and `ERR13760302` complete.
- BAM-native terminal-damage analysis: complete.
- Duplicate-collapsed consensus comparison: complete.
- Focused EsViritu dual-pass analysis: complete.

`ERR13760299` has the deep, genome-wide densovirus signal and strong first-position damage enrichment. `ERR13760302` is much shallower and has insufficient terminal opportunities for a positive damage conclusion.

## Project-wide EsViritu — complete

- Frozen scope: 768 runs, 732 BioSamples, two passes per run.
- Reconciled entries: 1,536/1,536.
- Outcomes: 1,534 complete LGE packages and two valid no-hit entries, both for `ERR13759787`.
- Retained evidence: per-pass transfer archives in staging and LabKey; compact density and canonical damage tables in Git.

The screen supports densovirus as the outstanding signal in `ERR13760299`. Recurrent High Island virus, gemycircularvirus, and avian-paramyxovirus labels are interpreted conservatively because their project-wide distributions are consistent with cross-mapping, capture cross-reactivity, or shared environmental/library material.

## Kraken2/core-nt — bounded checkpoint complete

- Positive smoke: `ERR13760299`, independently validated.
- Production results: 48/48 retained runs across shards 001 and 002, independently reconciled.
- Frozen full assignment: 48 validated transactions and 720 intentionally unprocessed rows; absent rows are not biological zeroes.
- Cluster `613052.0` exited 0. Process 1 never materialized. The residual late-materialization factory is explicitly paused with `JobMaterializeMaxIdle=0`; repeated removal requests were accepted by HTCondor, although the schedd continued to display the dormant factory ad at this snapshot.

The full 768-run classification was stopped by design after expert review. Core-nt independently corroborates densovirus in `ERR13760299` but also produces large, recurrent bacteriophage, coronavirus, and lentivirus assignments that lack EsViritu/direct-alignment support. A Bracken-amplified nominal HSV-1 outlier in `ERR13759674` is retained for targeted direct-remapping review, but no core-nt-only signal met the predefined gate for more cohort computation.

## Archival and repository state — complete

- Git contains only source, tests, frozen identities, compact text results, and documentation.
- No BAM, SIF, SRA, FASTQ, database, or tar archive is tracked.
- Large retained evidence remains in staging and is mirrored in LabKey. The 1,894-entry primary manifest and verification ledger match exactly and cover 15,167,302,909 bytes.
- `32783.md` is the main Markdown file for the experiment webpart and links to the analysis, results, operations, verification, and archival records.

## Bounded strong-signal follow-up — complete with seven unresolved time-limit holds

- Frozen scope: 125 runs (83 sentinels and 42 project-context runs).
- Successful validated transactions: 118.
- Unresolved: seven runs held after exceeding the 24-hour execution limit; these are not biological negatives.
- Evidence labels among validated runs: 51 broad host-associated sequence candidates, 37 shared-region/batch-pattern runs, 21 low-or-narrow signals, six non-independent reference-source controls, two negative-control-linked results, and one explicit negative-control background result.
- Retained evidence: compact tables in Git; mapped-only BAM/BAI and transaction records in staging and LabKey.

The follow-up does not convert sequence detection into an infection claim. Broad signals also occur in arthropod, environmental, and assay controls, and the no-input control limits interpretation of the mouse embryonic-stem-cell project. See [the detailed analysis](../analyses/strong-densovirus-follow-up/README.md).
