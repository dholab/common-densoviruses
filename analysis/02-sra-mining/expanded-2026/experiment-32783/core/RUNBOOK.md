# CHTC access-point and regeneration runbook

Run commands from `experiments/2026/32783` unless stated otherwise. The scientific overview is [32783.md](../32783.md); this file is for regeneration and operational recovery.

## Safety and authority

- Treat checksum-validated status/archive transactions and reconciliation tables as authoritative. HTCondor history and mutable shard ledgers are operational evidence only.
- SRA and FASTQ files belong only in execute-local scratch and must be removed after publication.
- Large BAM, SIF, database, and evidence archives belong in `/staging/groups/oconnor_group/32783` and LabKey, not Git.
- Do not modify experiment 32740. Its core-nt database is a read-only shared input identified by the lock in `provenance/`.
- Before releasing a held job, identify the hold cause and confirm that retry cannot overwrite a valid staged transaction.

## Local verification

```bash
pixi run test
bash tests/test_labkey_deposit.sh
git diff --check
```

The full test task covers Python unit tests, densovirus and EsViritu worker lifecycles, Kraken single-run and shard restart behavior, and real minimap2/samtools integration.

## Densovirus discovery and remapping

Render campaign descriptions and reconcile all 1,151 frozen runs:

```bash
pixi run python scripts/render_campaign.py --campaign smoke
pixi run python scripts/render_campaign.py --campaign production
condor_submit -dry-run /tmp/32783-smoke.ads campaigns/smoke/map.sub
condor_submit -dry-run /tmp/32783-production.ads campaigns/production/map.sub
pixi run python scripts/reconcile_campaign.py --allow-pending
pixi run python scripts/build_report.py
```

Every accepted result requires a success status, exact reference identity, BAM checksum, readable index, valid metrics, and no temporary publication object. The final expected state is 1,147 complete mapped results and four valid zero-hit results.

The pinned image is `/staging/groups/oconnor_group/32783/container/densovirus-sra-32783.sif`. Rebuild from `container/Apptainer.def`, run `apptainer test`, checksum the result, and run `tests/test_worker_integration.sh` inside it before use.

## Focused ancient-DNA analyses

Aggregate BAM-native damage and consensus outputs are committed under `results/`. The mapped-only source BAMs remain in staging. Regeneration commands and thresholds are recorded in the analysis-specific Markdown files:

- [BAM authenticity](../analyses/bam-authenticity/README.md)
- [Consensus comparison](../analyses/consensus-comparison/README.md)
- [Focused EsViritu](../analyses/esviritu/README.md)

## Project-wide EsViritu

The 768-run, two-pass campaign is complete: 1,534 packages and two valid no-hit entries across 1,536 expected entries. Do not resubmit it merely because an old queue file exists.

Validate one package and regenerate compact summaries with:

```bash
pixi run python scripts/validate_esviritu_lge_archive.py \
  --archive /staging/groups/oconnor_group/32783/esviritu/project/results/RUN.PASS.esviritu-lge.tar.gz \
  --checksum /staging/groups/oconnor_group/32783/esviritu/project/results/RUN.PASS.esviritu-lge.tar.gz.sha256 \
  --status /staging/groups/oconnor_group/32783/esviritu/project/results/RUN.PASS.status.json

pixi run python scripts/summarize_esviritu_project.py
pixi run python scripts/summarize_esviritu_damage_compact.py --help
```

Each LGE archive is an independent transfer unit. The complete damage matrix is archived in LabKey; the compact canonical summaries are in Git. See the [project-wide EsViritu record](../analyses/esviritu-project/README.md) for interpretation limits.

## Bounded Kraken2/core-nt checkpoint

The retained objective is exactly shards `core-nt-001` and `core-nt-002` (48 production runs) plus the independent `ERR13760299` smoke. Shards 003–032 are intentionally not results and must not be started without satisfying the evidence gate in the [core-nt analysis](../analyses/kraken-core-nt-project/README.md).

Independently reconcile the frozen 768-run assignment and summarize the retained packages:

```bash
PYTHONPATH=src python scripts/reconcile_kraken_core_nt_campaign.py

PYTHONPATH=src python scripts/summarize_kraken_core_nt.py \
  --source production=/staging/groups/oconnor_group/32783/kraken-core-nt/production/kraken-2.1.5-577463de/results \
  --source smoke=/staging/groups/oconnor_group/32783/kraken-core-nt/smoke/kraken-2.1.5-577463de-results \
  --run-output results/kraken-core-nt-project/run-summary.tsv \
  --taxon-output /staging/groups/oconnor_group/32783/archive/kraken-core-nt/all-taxa-summary.tsv \
  --viral-output results/kraken-core-nt-project/viral-summary.tsv
```

The active method is frozen in `campaigns/kraken-core-nt-production/method.json`. Its method ID is `b0b7e320689e43c2e58beb09523af0416a73a63336baacfe4ca5b392594f9b50`; the container SHA-256 is `577463de2bd1dc1567f99939ccf4687a337c05c838d37c8eec47fccf81648939`.

If shard 002 ever needs restart, submit only its dedicated manifest. The shard worker revalidates and skips published transactions, so it will process only unresolved runs after copying the database once. Never release the 31-shard factory without first rendering a new limited tranche and documenting the changed scientific objective.

## Bounded strong-densovirus follow-up

The production queue is exactly the 125 rows of
`manifests/strong-densovirus-sentinel.tsv`, including its selected context rows.
The 3,705-row project-denominator manifest is **not** a production queue.
The ten-run smoke includes human plasma, mouse whole blood, high mouse ES signal, no-input,
arthropod, air, narrow-breadth bat, Chiroptera fecal virome, turkey caecum, and
reference-source controls. DRR812500 remains production-only because its
86.9-GB compressed input would delay method validation.

```bash
python3 scripts/render_strong_densovirus_campaign.py --campaign smoke
python3 scripts/render_strong_densovirus_campaign.py --campaign production
condor_submit -dry-run /tmp/32783-strong-smoke.ads campaigns/strong-densovirus-smoke-with-blood-stream-v3/follow-up.sub
condor_submit -dry-run /tmp/32783-strong-production.ads campaigns/strong-densovirus-production-with-blood-stream-v3/follow-up.sub
```

The original nine-run smoke snapshot remains untouched under
`campaigns/strong-densovirus-smoke` and was submitted as cluster **614087**.
The binding mouse-blood category was restored with SRR23442248 (2.44-GB expected
input), submitted separately as **614088.0** from `strong-densovirus-smoke-blood`.
The combined ten-run `strong-densovirus-smoke-with-blood` snapshot is a frozen
scope record and was **not** submitted; do not resubmit the original nine jobs.
Both clusters participate in one production gate. The original unsubmitted
`strong-densovirus-production` snapshot is retained for provenance; the active
125-run replacement is `strong-densovirus-production-with-blood-stream-v3`,
still gated on successful plasma recovery and renewed resource validation.
The unsubmitted `strong-densovirus-production-with-blood` snapshot is also
superseded and retained unchanged.

Rendering never submits. Each campaign freezes a full-row manifest, queue,
reference lock, and byte-identical Task 4 worker snapshot. The launcher verifies
the payload checksums before running. Existing campaign files cannot silently
change on rerender; an intentional method change needs a separately named
campaign and renewed smoke validation. Absolute submit paths identify this
access point; render into a new destination after relocation.

Jobs use host Python 3 and Apptainer, require CHTC staging on x86_64 nodes,
and use the pinned runtime directly from the staged assets directory. No SIF,
BAM, SRA, FASTQ, or database transfers to the access point. Per-row CPU, MB memory,
expected input bytes, and complete source manifest rows are preserved. Corrected
KB disk requests are frozen separately in `resource-estimates.tsv`, with the
original row's request as a floor. Both materialization and idle
limits are initially 25; the original smoke factory contains nine jobs and its
whole-blood supplement contains one.
The 24-hour execution bound holds overlong jobs for diagnosis. Acquisition
failures (exit 10) retry at most twice; deterministic method failures (exit 20),
signals, unexpected exits, and exhausted acquisition attempts hold. Automatic
periodic release is disabled.

Inspect queue state and validate each published transaction:

```bash
condor_q -constraint 'StrongDensovirusCampaign =!= UNDEFINED' -af ClusterId ProcId StrongDensovirusRun JobStatus HoldReason MemoryUsage DiskUsage
bash worker/validate_strong_densovirus_result.sh \
  --result /staging/groups/oconnor_group/32783/strong-densovirus-follow-up/runs/RUN \
  --run RUN \
  --assets /staging/groups/oconnor_group/32783/strong-densovirus-follow-up/assets
```

Only after **all ten** smoke outcomes validate, failure reasons are understood,
and method/resource evidence is acceptable may production be submitted with
`condor_submit campaigns/strong-densovirus-production-with-blood-stream-v3/follow-up.sub`. A validated
failure package is explicit evidence of failure, not permission to ignore a
method defect. Stop production if the smoke exposes a load-bearing worker
defect; repair the worker in its own reviewed task and renew the smoke gate.
Never release an unrelated held job or broaden to denominator rows.

Compact campaign evidence belongs beside each campaign; logs remain ignored.
Transactions, including mapped BAM/assembly evidence, remain under
`/staging/groups/oconnor_group/32783/strong-densovirus-follow-up/runs`.
The worker serializes same-run retries, validates cached packages, quarantines
invalid/partial transactions, and deletes execute-local raw reads before atomic
publication. Validated cached smoke results can therefore be reused when their
method fingerprints match; a changed Python version or method can trigger a
fresh analysis with the earlier result quarantined.

### Disk-corrected method and retry

Method `strong-densovirus-stream-support-v2` streams original-library contig
support alignments and checks the producer exit code, preserving the same
mapped-primary/proper-pair support counts. Interrupted consumers terminate the
producer process group before raw cleanup. SRA is reclaimed after successful
extraction; obsolete SAM/BAMs and assembler work files are reclaimed at their
last use. The source method version and worker checksum participate in the
method fingerprint. An unchanged-method terminal failure remains cached; the
explicit corrected payload has a new fingerprint and quarantines old results
through the normal validated transaction path. There is no generic force flag.

The v2 disk budget uses `E=expected_bytes`, `B=bases`, and `R=read_count`:
`F=max(7E, 2B+512R)`. The read term allows 256 bytes of FASTQ overhead per record
and two records per reported read/spot, including when the observed layout
differs from the frozen declaration. The acquisition estimate reserves
`E+2.5F`; analysis reserves `4F` for FASTQ, one full SAM and concurrent BAM/sort,
candidate and assembler files. The larger phase receives 25% headroom plus
10 GiB fixed overhead, with a 40-GiB minimum and the source request as a floor.
The extraction allowance is informed by the [NCBI SRA Toolkit sizing
guidance](https://github.com/ncbi/sra-tools/wiki/08.-prefetch-and-fasterq-dump).
This is a conservative planning estimate; arbitrary record headers and high
secondary-alignment counts are not mathematically bounded by the metadata.
Actual resource use and holds still require inspection.

The corrected air request is 53,679,794 KiB (51.19 GiB). DRR812500 requests
3,745,622,338 KiB (3.49 TiB); estimates are never silently clamped to an unsafe
maximum. Eligible staging-node disk capacity was checked before rendering.
The full ten-run and 125-run v2 snapshots are replacements, preserving every
already-submitted snapshot. Render the independent corrected air retry with:

```bash
python3 scripts/render_strong_densovirus_campaign.py --campaign smoke-air
condor_submit -dry-run /tmp/32783-strong-air-v3.ads campaigns/strong-densovirus-smoke-air-stream-v3/follow-up.sub
```

Submit that one-job description only after verification. Do not blindly release
the original held job: it selects the old frozen worker and terminal failure.
Keep production gated on all ten successful, validated smoke outcomes and
acceptable corrected-method resource evidence. The v2 combined smoke snapshot
is a scope record until a deliberate submission is required; rendering does not
resubmit the original nine jobs or the blood supplement.
For another already-selected failed smoke control, use `--campaign smoke --run
RUN` to render a separate one-job snapshot. This selector rejects non-smoke
runs and cannot filter or expand the 125-row production scope.

## LabKey archival deposit

The payload manifest is explicit and immutable: SHA-256, byte count, source root, source path, and remote path. Validate it without network mutation, then deposit and stream-verify every object:

```bash
bash scripts/deposit_labkey_32783.sh \
  --manifest labkey-deposit.manifest.tsv \
  --validate-only

bash scripts/deposit_labkey_32783.sh \
  --manifest labkey-deposit.manifest.tsv
```

Authentication is read from an external environment file. Never copy the credential into this experiment or command output. See [ARCHIVE.md](../ARCHIVE.md) for the retained data classes and recovery order.

### Bounded final validation and preserved-transaction recovery

Plasma retry 614407.0 completed analysis but was held at the 4-GiB memory limit
while the v2 semantic validator materialized its 4.46-GB template table. Its
success-status/checksummed transaction remains usable evidence; a success status
inside an unpublished transaction does not itself pass the smoke gate. Leave the
held job untouched. Re-running acquisition would discard completed work.

Method `strong-densovirus-stream-support-v3` retains the v2 analysis and disk
policy and uses `strong-densovirus-bounded-validation-v2`. Template rows stream;
name uniqueness, deterministic duplicate representatives and the exact insert
median use temporary execute-local SQLite with an 8-MiB page cache and disk
sorting. Validation state is created after raw scratch reclamation, outside the
checksummed result, and removed on success or exception. All previous schema,
checksum, BAM/index, semantic, source and asset checks remain mandatory.

A validation-only recovery requires an independently pinned expected producer
fingerprint, the immutable producer campaign, and exactly one existing smoke
control. For example, with `TRANSACTION` and `EXPECTED_FINGERPRINT` set to the
reviewed transaction path and previously recorded fingerprint:

```bash
python3 scripts/render_strong_densovirus_campaign.py --campaign smoke --run SRR22753756 \
  --recover-transaction "$TRANSACTION" --expected-fingerprint "$EXPECTED_FINGERPRINT" \
  --producer-campaign campaigns/strong-densovirus-smoke-SRR22753756-stream-v2
condor_submit -dry-run /tmp/32783-plasma-validation-v3.ads \
  campaigns/strong-densovirus-smoke-SRR22753756-validation-v3/follow-up.sub
```

The one-job recovery payload freezes both the corrected validator and original
producer worker/manifest. Recovery acquires the normal per-run lock; checks the
transaction location, independent fingerprint, exact source row, producer bytes,
asset lock and assets; performs full result validation; and publishes by one
rename plus directory fsync. It never rewrites the producer method, checksums or
artifacts, never overwrites a final result, and safely revalidates an already
published matching result on repeat. Corruption remains unpublished. There is no
force or skip-validation switch.

The old v2 production snapshot remains immutable and must not be submitted with
its known unbounded validator. The v3 smoke scope contains the same ten controls;
its production replacement contains exactly 125 rows with materialization 25.
Production remains gated until the recovered plasma package and all ten current
smoke outcomes receive fresh strict validation and acceptable resource review.

### Production successor submitted after the ten-run gate

On 2026-11-03 the corrected 125-row
`strong-densovirus-production-with-blood-stream-v3` snapshot was submitted as
**cluster 615268**, with materialization and maximum idle both 25. All ten smoke
packages had passed fresh full validation with the committed bounded validator;
a prelaunch audit confirmed unchanged inventory hashes, producer fingerprints,
frozen source/payload identities and acceptable observed resource samples. The
plasma recovery **614428.0** exited 0 and preserved the original producer bytes;
no smoke acquisition or remapping was repeated for this recovery.

Monitor with `condor_q 615268` and inspect this snapshot's per-run logs. Submission
is the production start, not evidence that production analysis is complete. The
four superseded jobs **614087.1**, **614087.5**, **614087.8** and **614407.0** remain
held and untouched. All v2 and submitted v3 snapshots remain immutable.
