# Experiment 32783

This directory is the reproducible record for expanded densovirus discovery in SRA, full-read CHTC remapping, focused ancient-DNA authenticity work, a completed project-wide EsViritu screen, and a deliberately bounded Kraken2/core-nt checkpoint.

Start with [32783.md](32783.md). It is both the scientific overview and the main file to display from the LabKey `@files` webpart. Use the [analysis index](analyses/README.md) for question-specific methods and interpretations, the [results index](results/README.md) for compact tables, and [core/](core/README.md) for operational status and regeneration instructions.

The [archival record](ARCHIVE.md) distinguishes the Git source record from large evidence retained in LabKey and gives the recovery order.
The [decision ledger](DECISIONS.md) records why major scope, method, stopping, interpretation, and retention choices were made.

## Directory responsibilities

- `32783.md`: durable experiment overview, principal conclusions, decision record, and navigation.
- `DECISIONS.md`: concise rationale and interpretation limits for choices that changed the experiment.
- `analyses/`: one Markdown record per scientific question.
- `results/`: compact, machine-readable, Git-safe tables and reports.
- `core/`: campaign status and access-point runbook.
- `manifests/`, `metadata/`, `inputs/`, `references/`, and `provenance/`: frozen inputs and identities.
- `campaigns/`, `condor/`, `worker/`, `scripts/`, `src/`, and `tests/`: executable workflow and verification record.
- `docs/superpowers/`: approved design and execution plan for the final checkpoint/documentation tranche.

## Data-location policy

Git contains source code, tests, Markdown, frozen manifests, provenance, and compact text tables. It must not contain BAM, BAI, CSI, SRA, FASTQ, SIF, database, tar, or other large binary artifacts.

Large outputs remain under `/staging/groups/oconnor_group/32783` while the CHTC project is active and are mirrored to the experiment's LabKey `@files` collection through `scripts/deposit_labkey_32783.sh`. The completed WebDAV transfer used an explicit 1,894-object SHA-256 manifest, verified the authenticated identity and destination, rejected unsafe paths and secret-bearing filenames, and streamed every uploaded object back through SHA-256 verification. Credentials were read from an external environment file and are not stored in this repository.

Raw SRA and FASTQ inputs are temporary. Workers download them into execute-local scratch, validate them, and remove them after the retained analysis artifact is committed. Reusable databases are identified by immutable lock manifests; the approximately 340-GB core-nt database is not duplicated into this experiment archive.

## Primary local commands

Run from this directory:

```bash
pixi run test
pixi run python scripts/reconcile_campaign.py --allow-pending
pixi run python scripts/build_report.py
pixi run python scripts/summarize_esviritu_project.py --output-dir /path/to/full-output
pixi run python scripts/summarize_esviritu_damage_compact.py --help
pixi run python scripts/reconcile_kraken_core_nt_campaign.py
pixi run python scripts/summarize_kraken_core_nt.py --help
bash tests/test_labkey_deposit.sh
```

The complete command history, cluster identifiers, software/database identities, and acceptance checks are recorded in [VERIFICATION.md](VERIFICATION.md) and the [runbook](core/RUNBOOK.md). Mutable HTCondor ledgers are operational aids; checksum-validated status/archive commits and reconciliation tables are the result authority.

## Current scientific state

- Densovirus remapping: 1,151/1,151 qualified runs reconciled; 1,147 with hits and four valid zero-hit runs.
- Focused ancient-DNA analysis: complete for `ERR13760299` and `ERR13760302`.
- Project-wide EsViritu: 1,536/1,536 run/pass entries reconciled across 768 runs.
- Core-nt: the approved 48-run production checkpoint plus the independent `ERR13760299` smoke result are complete and validated; the other 720 assignments were not run by design.

See [32783.md](32783.md) for the scientific interpretation and the evidence threshold required before any additional core-nt tranche is justified.
