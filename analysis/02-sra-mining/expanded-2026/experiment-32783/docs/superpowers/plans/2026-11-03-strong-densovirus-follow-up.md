# Strong Densovirus Follow-up Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build and run a bounded, contamination-aware follow-up of the strongest densovirus signals in human, mammalian, arthropod, environmental, plant, and blank datasets.

**Architecture:** A tested local summarizer first turns existing mapped-only BAMs into comparable coverage, molecule-sharing, and divergence evidence. Frozen sentinel and complete-project manifests then drive restart-safe CHTC jobs that download full runs into scratch, perform expanded competitive mapping and assembly, commit compact/evidence packages to staging, and delete raw inputs. Reconciliation and documentation separate BioSample-level biological observations from technical runs and contamination controls.

**Tech Stack:** Python 3.12, pysam/samtools/minimap2, SRA Toolkit, assembly and taxonomic tools selected from existing reproducible containers, Apptainer, HTCondor, pixi/pytest, LabKey WebDAV.

**Spec:** `docs/superpowers/specs/2026-11-03-strong-densovirus-follow-up-design.md`

## Global Constraints

- Work on `master`; explicitly stage only experiment-32783 files.
- Do not touch protected Claude reconcile work or experiment 32740.
- Do not commit large/binary scientific artifacts.
- Treat BioSample—not run—as the biological unit.
- Remove execute-local SRA/FASTQ intermediates after validated result commitment.
- Make infection claims only after orthogonal biological evidence; mapping establishes sequence association only.

## Review Focus

- Narrow, high-depth pileups must not outrank broad, independently supported genomes.
- Shared exact fragments with blanks/high libraries must remain visible after aggregation.
- Paired and single-end libraries must produce comparable template counts without double counting.
- Missing/incorrect project metadata must fail closed rather than silently shrink denominators.
- Re-accessioned runs and technical replicates must not inflate BioSample-level support.

---

### Task 1: Existing-BAM forensic metrics

**Files:**
- Create: `src/densovirus_sra/strong_signal.py`
- Create: `scripts/summarize_strong_densovirus_signals.py`
- Create: `tests/test_strong_signal.py`
- Create: `results/strong-densovirus-follow-up/existing-bam-metrics.tsv`
- Create: `results/strong-densovirus-follow-up/shared-coverage.tsv`
- Create: `results/strong-densovirus-follow-up/exact-fragment-sharing.tsv`
- Create: `results/strong-densovirus-follow-up/consensus-divergence.tsv`

**Interfaces:**
- Consumes: SAM records, five-reference FASTA, and `results/sra-densovirus-metadata.tsv`.
- Produces: deterministic coverage, deduplicated molecule, shared-coordinate, exact-fragment, and consensus-divergence tables.

- [ ] Write failing synthetic tests for breadth thresholds, disjoint/shared intervals, reverse alignments, CIGAR-aware endpoints, exact molecule sharing, and callable consensus divergence.
- [ ] Run `pixi run pytest tests/test_strong_signal.py -q` and confirm failure for missing interfaces.
- [ ] Implement typed pure functions in `strong_signal.py` and a CLI that streams `samtools view` output without loading BAMs into Git.
- [ ] Run the focused tests and then `pixi run test`.
- [ ] Generate the four compact tables from the frozen mapped BAMs and independently spot-check `PRJNA1081457` and `SRR1754708` with samtools.
- [ ] Commit the implementation, tests, and compact tables.

### Task 2: Freeze the sentinel and project scopes

**Files:**
- Create: `manifests/strong-densovirus-sentinel.tsv`
- Create: `manifests/strong-densovirus-project-runs.tsv`
- Create: `provenance/strong-densovirus-selection.json`
- Create: `scripts/build_strong_densovirus_manifests.py`
- Create: `tests/test_strong_densovirus_manifests.py`

**Interfaces:**
- Consumes: existing metadata, NCBI/ENA run metadata, selected accessions/projects in the spec.
- Produces: unique run rows with BioSample, BioProject, material, role, source/reference circularity, resources, and selection rationale.

- [ ] Write failing tests for exact sentinel membership, complete four-project denominators, duplicate/re-accessioned identities, absent BioSamples, and deterministic output.
- [ ] Implement cached metadata parsing and fail-closed manifest generation.
- [ ] Fetch/cache authoritative project metadata and record request dates/checksums.
- [ ] Generate manifests twice and verify byte-for-byte determinism.
- [ ] Review project run counts against NCBI/ENA totals and commit.

### Task 3: Provision the expanded competitive reference and runtime

**Files:**
- Create: `scripts/provision_strong_densovirus_assets.sh`
- Create: `provenance/strong-densovirus-reference-lock.json`
- Create: `references/strong-densovirus-reference-metadata.tsv`
- Create: `tests/test_strong_densovirus_assets.sh`

**Interfaces:**
- Consumes: the five original references, frozen Densovirinae accession set, relevant host/insect/vector/adaptor references, and pinned source checksums.
- Produces: staged competitive FASTA/index and a checksum-pinned runtime image usable by CHTC workers.

- [ ] Write failing provisioning tests for checksum enforcement, unique names, taxonomic/source labels, index integrity, and blocked mutable downloads.
- [ ] Freeze the accession/reference policy and source checksums; retain accession metadata rather than bulk sequence in Git.
- [ ] Build and validate the staged assets and Apptainer runtime.
- [ ] Run synthetic competitive-mapping tests showing ambiguous and unique reads are distinguished.
- [ ] Commit source, tests, and provenance only.

### Task 4: Implement restart-safe competitive mapping and assembly workers

**Files:**
- Create: `worker/run_strong_densovirus_follow_up.sh`
- Create: `worker/validate_strong_densovirus_result.sh`
- Create: `src/densovirus_sra/strong_signal_archive.py`
- Create: `tests/test_strong_densovirus_worker.sh`
- Create: `tests/test_strong_signal_archive.py`

**Interfaces:**
- Consumes: one manifest row, pinned runtime/assets, and execute-local SRA reads.
- Produces: atomic staging transaction with mapped evidence, deduplicated metrics, competitive assignments, consensus/assembly, taxonomic contamination metrics, method/status JSON, and checksums; no raw SRA/FASTQ.

- [ ] Write failing lifecycle tests for single/paired runs, no hits, retryable acquisition failure, deterministic method failure, stale transaction quarantine, duplicate collapse, and raw-input cleanup.
- [ ] Implement download, competitive mapping, deduplication, assembly, contamination classification, packaging, validation, and atomic commit.
- [ ] Add an integration fixture with true target reads, closer arthropod competitors, vector reads, and exact carryover fragments.
- [ ] Run focused and full suites; commit.

### Task 5: Render, smoke-test, and launch the bounded CHTC campaigns

**Files:**
- Create: `scripts/render_strong_densovirus_campaign.py`
- Create: `campaigns/strong-densovirus-smoke/`
- Create: `campaigns/strong-densovirus-production/`
- Create: `tests/test_strong_densovirus_campaign.py`
- Modify: `core/RUNBOOK.md`

**Interfaces:**
- Consumes: frozen manifests and worker resource estimates.
- Produces: native-parseable HTCondor submit files with bounded materialization and immutable queue metadata.

- [ ] Write failing tests for exact queue membership, per-run resources, staging requirements, bounded materialization, retries, and no access-point binary return.
- [ ] Render campaigns and pass native `condor_submit -dry-run` checks.
- [ ] Run a smoke panel containing human plasma, mouse blood, no-input, arthropod, environmental, and narrow-pileup controls.
- [ ] Validate smoke outputs and resource use before launching production.
- [ ] Monitor, diagnose, and retry held/failed jobs without widening scope.

### Task 6: Reconcile and interpret at run, BioSample, and project levels

**Files:**
- Create: `src/densovirus_sra/strong_signal_reconcile.py`
- Create: `scripts/reconcile_strong_densovirus_follow_up.py`
- Create: `scripts/report_strong_densovirus_follow_up.py`
- Create: `tests/test_strong_signal_reconcile.py`
- Create: `results/strong-densovirus-follow-up/run-summary.tsv`
- Create: `results/strong-densovirus-follow-up/biosample-summary.tsv`
- Create: `results/strong-densovirus-follow-up/project-summary.tsv`
- Create: `results/strong-densovirus-follow-up/candidate-interpretation.tsv`

**Interfaces:**
- Consumes: validated staging transactions and frozen manifests.
- Produces: fail-closed reconciliation and compact evidence/interpretation tables that preserve technical versus biological units.

- [ ] Write failing tests for missing/corrupt transactions, technical replicates, re-accessioned runs, source-reference controls, blanks, project denominators, and interpretation gates.
- [ ] Implement reconciliation and reporting.
- [ ] Independently validate top candidates and contamination controls from raw packages.
- [ ] Run full tests and commit compact results.

### Task 7: Long-term documentation, Git audit, and LabKey archive

**Files:**
- Create: `analyses/strong-densovirus-follow-up/README.md`
- Modify: `analyses/README.md`
- Modify: `32783.md`
- Modify: `DECISIONS.md`
- Modify: `VERIFICATION.md`
- Modify: `ARCHIVE.md`
- Modify: `core/STATUS.md`
- Modify: `results/README.md`
- Create: supplemental LabKey manifests and verification ledgers.

**Interfaces:**
- Consumes: reconciled scientific outputs and staging inventory.
- Produces: concise question/method/result/interpretation documentation and checksum-verified durable evidence.

- [ ] Document selection logic, complete denominators, divergence, shared-region and blank-sharing results, contamination evidence, unresolved alternatives, and escalation decisions.
- [ ] Link the new analysis from the main `@files` navigation and indexes.
- [ ] Run full tests, Markdown-link audit, `git diff --check`, tracked-size/suffix audit, and secret scan.
- [ ] Package only validated large evidence, deposit to LabKey, and stream-verify every remote hash.
- [ ] Commit only explicit small text/source paths and record final commit/archive checksums.
