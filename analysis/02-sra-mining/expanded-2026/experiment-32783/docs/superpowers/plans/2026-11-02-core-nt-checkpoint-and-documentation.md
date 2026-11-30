# Core-nt Checkpoint and Documentation Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Finish and validate the 48-run core-nt checkpoint, then produce a durable Git and LabKey record for experiment 32783.

**Architecture:** Freeze the late-materialization factory without interrupting its running process, reconcile only immutable validated outputs, and organize documentation around `32783.md`. Generate a credential-safe WebDAV deposit from explicit manifests and verify remote bytes by SHA-256.

**Tech Stack:** HTCondor 26, Python/pixi tests, Bash, SHA-256, curl/WebDAV, Markdown, Git.

**Spec:** `docs/superpowers/specs/2026-11-02-core-nt-checkpoint-and-documentation-design.md`

## Global Constraints

- Work directly on `master`, as explicitly authorized by the user.
- Do not modify Claude work from today or yesterday, including the protected EsViritu reconciliation files identified in the session record.
- Never commit BAM, tar, SIF, database, FASTQ, SRA, or other large binary artifacts.
- Never print, copy into Git, or upload credentials.
- Do not interrupt the already-running `core-nt-002` process.

## Review Focus

- Factory pause must prevent process 1 without holding or evicting process 0.
- Reconciliation must reject missing, corrupt, method-mismatched, or checksum-mismatched packages.
- Documentation must not describe the checkpoint as a complete cohort survey.
- Relative Markdown links must resolve both in the repository and when mirrored under LabKey `@files`.
- The WebDAV manifest must not allow symlink escapes, secret-bearing paths, duplicate destinations, or unverifiable transfers.

---

### Task 1: Freeze and validate the checkpoint

**Files:**
- Modify after completion: `core/STATUS.md`
- Generate: `results/kraken-core-nt-project/reconciliation.tsv`

- [ ] Set `JobMaterializeMaxIdle=0` for cluster 613052 and verify process 0 remains running while process 1 is absent.
- [ ] Monitor shard 002 to terminal state without disturbing it.
- [ ] Independently validate all 24 shard-002 archives, checksums, method identities, and count invariants.
- [ ] Run strict reconciliation and verify 48 validated production results plus the separately identified smoke result.
- [ ] Remove the residual factory only after shard 002 is safely complete and record the action.

### Task 2: Interpret the 48-run checkpoint

**Files:**
- Modify: `analyses/kraken-core-nt-project/README.md`
- Modify: `results/kraken-core-nt-project/README.md`

- [ ] Compare core-nt with EsViritu and direct densovirus mapping using normalized, method-appropriate quantities.
- [ ] Identify concordant findings, recurrent classifier-only artifacts, and any novel candidate requiring direct remapping.
- [ ] Apply the prespecified stopping gate and state whether additional core-nt work is justified.

### Task 3: Build the durable documentation hierarchy

**Files:**
- Modify: `32783.md`
- Modify: `README.md`
- Modify: `analyses/README.md`
- Modify: `core/STATUS.md`
- Modify: `core/RUNBOOK.md`
- Modify as needed: question-specific `analyses/*/README.md`
- Modify: `VERIFICATION.md`

- [ ] Make `32783.md` the concise scientific entry point with status, findings, decisions, limitations, and navigation.
- [ ] Ensure every analysis branch records scope, inputs, method, outputs, result, interpretation, and limitations.
- [ ] Record the panel's core-nt stopping decision and resumption gate.
- [ ] Verify all local Markdown links resolve.

### Task 4: Create and execute the LabKey archival deposit

**Files:**
- Create: `scripts/deposit_labkey_32783.sh`
- Create: `labkey-deposit.manifest.tsv`
- Create after upload: `labkey-deposit.sha256`
- Modify: `README.md`
- Modify: `VERIFICATION.md`

- [ ] Add tests or dry-run checks for manifest parsing, source containment, duplicate destinations, secret-name rejection, and checksum verification.
- [ ] Build an explicit deposit containing the Markdown hierarchy, compact results/provenance, mapped-only densovirus artifacts, EsViritu LGE archives, and validated core-nt checkpoint packages; exclude raw SRA/FASTQ and impractical reusable databases.
- [ ] Authenticate to the expected LabKey identity, preflight the experiment 32783 WebDAV destination, upload, and stream-verify every remote SHA-256.
- [ ] Record the remote layout and manifest checksum without recording credentials.

### Task 5: Verify and commit the reproducibility record

**Files:**
- Modify: `.gitignore`
- Modify: any tested source and test files already pending for the core-nt campaign

- [ ] Run the full experiment test suite and all worker integration tests.
- [ ] Audit tracked and staged files for binaries, forbidden suffixes, secrets, and unexpectedly large objects.
- [ ] Verify Markdown links and compare documented counts against authoritative reconciliation files.
- [ ] Request a final independent review, address important findings, and commit only experiment-32783 work while excluding protected Claude files.
