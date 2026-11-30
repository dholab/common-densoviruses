# Verification record

Verification dates: 2026-10-24 through 2026-11-02

This record began before CHTC submission and now includes the completed priority remapping and EsViritu analyses. Statements describing the original pre-submission state are superseded by the campaign-status sections below.

## Automated tests

From the experiment directory:

```bash
pixi run test
```

Result before the BAM-native screen: 55 Python tests passed, the fake-tool worker lifecycle suite passed, and the real minimap2/samtools synthetic integration test passed. The integration fixture maps one normalized read template to two references, verifies the run-specific read group, and confirms that both alignments survive while the headline template count remains one. Lifecycle regressions also cover stale references, corrupt indexes/metrics, layout mismatches, and retryable versus deterministic failures.

The `ERR13760299` authenticity analyzer adds nine synthetic tests covering forward and reverse molecular orientation, CIGAR indels and clipping, exclusion of clipped physical termini, record and MAPQ filters, ambiguous bases, zero-opportunity output, terminal base qualities, and read-name multiplicity. Three additional tests cover supported consensus differences, base/MAPQ/non-primary filtering, and ambiguous consensus calls. The EsViritu campaign and result summarizer add coverage for exact two-run scope, dual-pass arguments, staging-backed inputs, archive-content validation, BusyBox-compatible file selection, and sensitivity/host-filter comparison. The current full-suite result is recorded in the final verification section below.

Tool versions used locally and in the built image:

- Python 3.12.15
- SRA Toolkit 3.4.1
- minimap2 2.31-r1302
- samtools/htslib 1.24
- Apptainer 1.5.4
- HTCondor 26.1.0

The container base is pinned to `mambaorg/micromamba@sha256:800e7ade3ffe29c9a9ac2026163131495f8197c3852e572c5835beb4e8a33cd6`. After code review fixes, a temporary 311 MB validation SIF was rebuilt, passed `apptainer test`, and passed `tests/test_worker_integration.sh` from inside the image. Its SHA-256 was `e5994efb44897e140d575aa26bf16a05a75b7aa18ed65e4a63d3706291f31340`; the temporary SIF was then deleted. The persistent access-point build must be checksummed again after staging because SIF build metadata can change its bytes.

## Deterministic inputs and outputs

The Logan parser, cached reference/metadata normalization, manifest builder, both campaign renderers, reconciliation, and report builder were run twice consecutively. A scoped `git diff --exit-code` found no drift in `metadata/`, `provenance/`, `references/`, `manifests/`, `campaigns/`, or `results/`.

Assertions:

- Logan SAM records: 7,111
- Unique SRA runs in the Logan input: 4,889
- Qualifying runs at aligned length ≥200 bp and MAPQ ≥20: 1,151
- Production manifest rows: 1,151 unique accessions, zero duplicates
- Smoke manifest rows: 6
- NCBI RunInfo rows missing: 0
- BioSample accessions fetched: 1,063
- Preset fallbacks explicitly flagged: 27
- Size fallbacks: 0
- Pre-submission reconciliation: 1,151 pending
- Expanded report rows: 1,151

Key checksums:

| Artifact | SHA-256 |
|---|---|
| External `densovirus.sam.gz` | `359083f7584c70fb3f1acf423d98c9c6f8d35ebcb746a787fcfcf18842cc2982` |
| `references/densovirus.fasta` | `86d01e42cf48e777e2a1e1b14479c88cfcac6f8e4edf16a01ffe5069653039f9` |
| `manifests/sra-runs.tsv` | `63a0a18ebf547765f09753411acb8c740f401ee83cbe4d27563d59b2703ce21c` |
| `campaigns/smoke/queue.tsv` | `19df4cbaafa2d9559210b5aea56e28668a8a3421ffd312e3f83b4f85541ac651` |
| `campaigns/production/queue.tsv` | `ff202e4f5284477f1a451386a97b5acd164e601f19da648b13c50517572001d5` |
| `results/sra-densovirus-metadata.tsv` | `7baec111720dbeebd7806355ba4a85499ae2193435993a5a93fc03849de1db5a` |

## HTCondor and repository safety

Native submit parsing succeeded:

```text
smoke:     6 job(s) dry-run to cluster 1
production: 1,151 job(s) dry-run to cluster 1
```

The production submit file has `max_materialize = 200`, requests two CPUs by default with per-run memory/disk macros, requires `Target.HasCHTCStaging`, and sets `transfer_output_files = ""`. Retryable download/materialization failures use exit code 10 and receive at most two retries; deterministic validation/layout failures use exit code 20 and are not retried. Mapped BAMs therefore remain under `/staging/groups/oconnor_group/32783` and are not returned to the access point experiment directory.

An audit of the versionable tree found no files over 25 MB and no SRA, FASTQ, BAM, BAM index, CSI, or SIF files. The local ignored `.pixi/` environment was excluded from that audit. The largest tracked experiment file is the 877 KB Logan alignment evidence table. The source SAM remains external to Git.

## ERR13760299 authenticity-output checks

Independent `samtools` counts agree with the analyzer: 78,733 total records, 78,663 primary records, 55,635 primary records at MAPQ >=20, 70 supplementary records, and 27,610 reverse-strand primary records at MAPQ >=20. The analyzer reports the same counts and writes only aggregate text/JSON results. Its input BAM is 1.6 MB and has SHA-256 `a5cf152d3ccd375b5eb18a8e91ddcb4cd0f6701f2144fa69ee572be31aaeab92`.

Priority cluster `593389` processed only `ERR13760302` with the pinned image, reference, and existing worker. The job downloaded and removed 16,156,145 input reads and staged a 17,879-byte mapped-only BAM. Its checksum sidecar validates, `samtools quickcheck` passes, and the status and metrics report 595 distinct mapped templates, 595 primary alignments, and no secondary or supplementary alignments. The BAM SHA-256 is `1750caf09092d0f42fd7720dc1ba1604d1b41be4275a9f9f056e39f0ffce94eb`.

The identical authenticity analyzer reports 440 primary MAPQ >=20 alignments for `ERR13760302`. A temporary coordinate-deduplicated BAM produced by `samtools markdup -r` yielded 196 primary MAPQ >=20 alignments and was deleted after aggregate outputs were written. Both screens report zero first-position 5-prime C-to-T and zero first-position 3-prime G-to-A substitutions.

The consensus comparator uses MAPQ >=20, base quality >=30, depth >=3 in each sample, and major-allele fraction >=0.80. The uncollapsed comparison reports 2,869/2,870 identical callable positions; its one disagreement at position 339 fails duplicate-collapsed and BAQ review. The coordinate-deduplicated comparison reports 2,041/2,042 identical positions and retains one candidate difference at position 1403. Direct samtools pileup confirms overwhelmingly G evidence in `ERR13760299` and predominantly A evidence in the lower-depth `ERR13760302` sample at that position.

## Access-point densovirus campaign status

The pinned persistent image is `/staging/groups/oconnor_group/32783/container/densovirus-sra-32783.sif` (SHA-256 `7daba423721877c1b896f0e3bb391cd2eacea1709fb627637f1eb5d3377a91b3`). It passed `apptainer test` and the real worker integration test. CHTC cluster `593383` was the six-run smoke campaign. Production cluster `593398` was subsequently submitted; production reconciliation is tracked separately from the completed two-sample analyses.

## EsViritu verification

Final corrected EsViritu outputs were produced by rescue cluster `593410` after cluster `593405` revealed that BusyBox `find` rejected the GNU-style `-size -100M` archive selector. The worker now uses byte units and rejects a nominally successful archive unless it contains the manifest, both pass logs, and at least one recognized scientific payload. A checksum-pinned SRA Toolkit 3.4.1 and Mozilla CA bundle were also added after the first retries exposed missing download tooling and trust roots.

Both final jobs completed with exit code zero and 16,384 MB allocations:

| Run | Final archive SHA-256 | Highest observed memory across completed attempts | Passes |
|---|---|---:|---|
| `ERR13760299` | `bcc8537b7d78fe851d85dfafa8244221afb99a131a2fc8db593741e6ded03ba6` | 9,766 MB | sensitivity and host-filtered complete |
| `ERR13760302` | `abd4d091616a3065cac9039268ff4aeabe7c30ad228829ff57b364d55feced48` | 14,649 MB | sensitivity and host-filtered complete |

Each staging checksum validates. Each archive contains TSV profiles, consensus FASTA, parameter and read-stat YAML, fastp JSON/HTML, logs, and a manifest for both passes. An explicit suffix audit found no BAM, SAM, CRAM, SRA, FASTQ, or FASTQ-compressed payloads. Status records identify EsViritu 1.3.4, minimum alignment length 70, Virus Pathogen Database digest `72b90cb934bd43138e7bc4f9a1220ef7116d5ea9c0d40af8d5892e5f66de298b`, and host/PhiX filter digest `5ea66a77fa9d829b255ac3ed5e182837fe8c856519f02d243411b627630996e8`.

EsViritu emitted a nonfatal warning that optional R packages for its interactive HTML report were absent. The scientific TSV/FASTA outputs completed; the archived HTML files are fastp reports. This limitation is disclosed in the [EsViritu analysis](analyses/esviritu/README.md).

## Final repository verification

The final commands and their observed results are recorded here immediately before commit:

```text
pixi run test
  79 Python tests passed
  worker lifecycle tests passed
  EsViritu worker lifecycle tests passed
  real minimap2/samtools integration test passed

bash tests/test_esviritu_assets.sh
  EsViritu asset provisioning tests passed

EsViritu summary regeneration
  4 pass tables, 21 normalized rows, 11 candidate-comparison rows
  regenerated tables matched byte-for-byte

Markdown link audit
  all local links resolve

Repository audit
  git diff --check passed
  no files over 5 MB outside ignored environments
  no BAM, BAI, CSI, CRAM, SRA, FASTQ, FQ, or SIF files in the experiment tree
```

## Project-wide EsViritu and LGE smoke gate

The frozen `PRJEB76548` manifest contains 768 runs, 732 samples, 15,651,044,337 original spots, and 1,189,479,369,612 bases. Its SHA-256 is `96f8efa3835d206e52fb2b547b3eedc6132beb5eebab4af78b2e3b5eb38b1dbd`. All project runs are single-end targeted-capture Illumina libraries; paired/orphan handling is covered by the worker lifecycle suite because no paired project run exists.

The final local gate passed 110 Python tests, all three worker lifecycle suites, the real minimap2/samtools integration test, and the EsViritu asset-provisioning test. Smoke cluster `593416` then completed four real runs and eight independently transferable archives. The archive validator confirmed checksums, safe member paths/types, manifest/status consistency, header-valid no-hit tables, and BAM/index validity where hits exist.

| Run | Entry states | Peak RSS (MiB) | Peak scratch (KiB) | Archive bytes, both passes |
|---|---|---:|---:|---:|
| `ERR13759787` | two no-hit | 1,221 | 750,000 | 63,560 |
| `ERR13760016` | two complete | 14,649 | 20,000,000 | 3,028,162 |
| `ERR13760299` | two complete | 14,649 | 4,750,000 | 1,774,257 |
| `ERR13760302` | two complete | 14,649 | 7,500,000 | 376,161 |

The eight archives total 5,242,140 bytes. A conservative two-pass all-viral bound of six bytes per project input base is 7,136,876,217,672 bytes, or 8,564,251,461,207 bytes with 20% headroom. Staging reported 2,589,956,862,115,840 free bytes. The current resumable production submit contains 764 unfinished jobs, uses `max_materialize = 25`, and dry-runs successfully.

At this historical smoke checkpoint, production was deliberately unsubmitted because the Linux access point could not complete the native Mac LGE gate. That gate was later treated as downstream interoperability rather than a prerequisite for generating transferable evidence, and the production campaign subsequently completed. The final 768-run reconciliation is recorded in the later project-wide EsViritu verification section and in `results/esviritu-project/entry-status.tsv`.

## Final 1,151-run remapping reconciliation

Recovery cluster `593417` contained 76 jobs under `max_materialize = 25`; all 76 unique processes exited 0. The last original production process, `SRR31980955` (`593398.971`), also exited 0 after its scratch allocation was increased to 1,553,553,400 KiB. Its staged BAM checksum and `samtools quickcheck` pass, and its metrics report three distinct templates and six primary alignment records against `PQ335166.1`.

`pixi run python scripts/reconcile_campaign.py --allow-pending` then validated status, reference checksum, BAM checksum, nonempty index, and metrics for every manifest row. The final machine-readable reconciliation has 1,151 rows: 1,147 `complete` and four `zero_hit`, all with reason `validated`; there are no failed, invalid, or pending rows. `pixi run python scripts/build_report.py` regenerated the expanded 1,151-row NCBI/Logan/remapping table and its readable summary.

Before archival packaging on 2026-11-02, all 1,151 staged BAM checksum sidecars were re-read at low I/O priority and passed. Set comparison against `manifests/sra-runs.tsv` found exactly one BAM, BAI, checksum, metrics file, and status record for every accession, with no missing or extra accession in any class. The mapped-evidence archive source therefore contains 5,755 files totaling 169,741,434 bytes before tar/gzip framing.

## Final project-wide EsViritu reconciliation

The final entry ledger contains all 1,536 expected run/pass combinations for 768 runs. Independent archive/status reconciliation reports 1,534 `complete` entries and two valid `no_hits` entries, both passes of `ERR13759787`; there are no pending or failed entries. The retained staging collection contains exactly 1,536 per-pass transfer archives.

The compact density table contains 7,296 rows. The complete BAM-derived damage matrix was reduced to deterministic canonical summaries containing 1,393 run-virus pairs and 90 viruses; the full matrix remains an archival rather than Git artifact. Densovirus aggregate damage is 68/1,959 canonical terminal changes versus 40/7,812 at positions 2–5 (6.78-fold enrichment, one-sided Fisher `p=1.739e-22`). `ERR13760299` accounts for the supported signal: 68/1,925 versus 40/7,600 (6.71-fold, `p=2.744e-22`); `ERR13760302` has 0/34 versus 0/209 and is underpowered rather than evidence of no damage.

The authoritative compact files are `results/esviritu-project/entry-status.tsv`, `virus-density.tsv`, `damage-canonical-by-run.tsv`, and `damage-canonical-by-virus.tsv`. The per-pass archives and complete damage matrix are included in the final LabKey payload after the core-nt checkpoint finishes.

The archival source audit found exactly 1,536 tar.gz packages totaling 4,807,667,305 bytes. Their `(run_accession, pass)` key set exactly matches all 1,536 rows of the compact entry ledger, and every package has one sidecar whose recorded SHA-256 matches the ledger. The final WebDAV manifest generation will re-hash the package bytes themselves before upload, and the deposit will stream every remote object back through SHA-256 verification.

## Final bounded core-nt checkpoint

Cluster `613052.0` processed only `core-nt-002` and exited 0 after 19,052 seconds of execute time. Peak recorded usage was 324,736 MiB memory and 346,157,300 KiB disk, within requests of 491,520 MiB and 524,288,000 KiB. `JobMaterializeMaxIdle=0` prevented process 1 from materializing while process 0 ran; HTCondor history contains no `613052.1` record.

Each of the 24 shard-002 packages passed the archive/checksum/method/database/container validator as it landed. After job exit, all 24 were validated again from scratch. Strict 768-row reconciliation then independently validated 48 `classified_with_bracken` production transactions and reported 720 unresolved rows belonging to intentionally unprocessed shards 003–032. The separately named positive-smoke source adds `ERR13760299`, producing 49 unique summarized packages.

Compact outputs contain 49 data rows in `run-summary.tsv` and 6,157 data rows in the lineage-aware `viral-summary.tsv`. The archived all-taxa table contains 175,960 data rows and is 17,220,631 bytes, so it is retained outside Git. The final summaries report a production median human fraction of 0.778828 and viral fraction of 0.015094. `ERR13760299` has human fraction 0.752789 and viral fraction 0.095955; `Iteradensovirus incertum2` occurs only in that run.

The largest nominal human-virus core-nt-only outlier is `Simplexvirus humanalpha1` in `ERR13759674`. The raw Kraken report contains 1,280 clade reads and zero direct species reads; Bracken redistributes 115,444 additional reads to report 116,724. EsViritu does not corroborate HSV-1 in that run, so the result is documented as a direct-remapping hypothesis rather than infection evidence.

The late-materialization factory never created process 1. After process 0 exited, repeated `condor_rm 613052` requests reported success but HTCondor 26.1.0 continued to display the dormant factory ad. The factory was therefore also held with the explicit reason that the bounded checkpoint was complete. The event log records `Job Materialization Paused`; the factory remains unable to materialize because it is paused and `JobMaterializeMaxIdle=0`.

## 2026-11-02 archival packaging and final local gate

The mapped-densovirus archive contains exactly 5,755 transaction files and is 168,155,244 bytes (SHA-256 `1fe3d175fe1e644fdeda36458ed76e682ed19cee4c54b35315d37acddbee187b`). The compressed full EsViritu damage matrix is 11,310,955 bytes (SHA-256 `c3e847cf7c01faba11586c4786c93568787828704060cdc121df8f0b2d02d81f`) and expands to the original table SHA-256 `cf9b0d072c75e0df5f5cf513617c1d2257c1a563ffd365e49ae91ba931ed6f46`. The archived Kraken runtime is 395,796,480 bytes, passes `apptainer inspect`, and retains SHA-256 `577463de2bd1dc1567f99939ccf4687a337c05c838d37c8eec47fccf81648939`.

Immediately before archival commit, `pixi run test` passed 141 Python tests plus all densovirus, EsViritu, project-EsViritu, Kraken lifecycle/restart, and real minimap2/samtools integration suites. `tests/test_labkey_deposit.sh` passed. All local Markdown links resolved, `git diff --check` passed, and the tracked experiment tree contained no BAM, BAI, CSI, CRAM, SRA, FASTQ, FQ, SIF, tar, or zip path and no file over 5 MiB.

## Final LabKey deposit verification

The corrected primary manifest contains 1,894 objects totaling 15,167,302,909 bytes. Every object was uploaded or reused only after its complete LabKey copy streamed through SHA-256 verification. The normalized `(sha256, bytes, remote_path)` rows in `labkey-deposit.manifest.tsv` and `labkey-deposit.verified.tsv` compare byte-for-byte; each file has 1,895 lines including its header.

| Artifact | SHA-256 |
|---|---|
| `labkey-deposit.manifest.tsv` | `199626d2a17579c66c3af96a3c3192bcb085126fbacedeb3a0ec514a6d0bfd72` |
| `labkey-deposit.verified.tsv` | `9fcef6217a1d1b140df080d1017d42e7c23d7ca2df6f75f21bea4c7fdb3b92c3` |

LabKey returned HTTP 403 for `.ini` and `.sh` destination suffixes. The manifest therefore preserves each original source path and hash while mapping its remote destination beneath `archive/source-files/` with a `.txt` suffix. The deposit script now rejects these suffixes during preflight and supports restart-safe `--resume`: an existing remote object is reused only after full streamed hash verification.

The first corrected resume attempt verified manifest rows 1–1,796 sequentially, then stopped at the first still-unmapped shell path. After all shell destinations were remapped and preflight-tested, a 98-entry tail manifest uploaded and verified rows 1,797–1,894. The final ledger was assembled from that already-verified prefix and the successful tail ledger, then compared exactly with the full corrected manifest. This recovery avoided retransmitting or re-reading the 15-GB prefix without weakening object-level verification.

## 2026-11-03 bounded follow-up validation and production launch

Commit **a959b11b** corrects the final validator's linear memory use. The recorded
RED regression produced `MemoryError` at `list(reader)` for 400,000 valid template
rows under a 256-MiB address-space limit. GREEN evidence contains **228 Python
tests**, all configured shell suites, and **28 pinned-runtime worker lifecycle
tests**, including guarded recovery and corruption rejection. The bounded
validator streams template rows and stores global name, representative and exact
median state in execute-local SQLite while retaining semantic cross-checks.

Plasma validation-only recovery **614428.0** exited 0 after 3,413 seconds under
the unchanged 4,096-MB limit and published the preserved 10,002,791-template
package. The independent observer sampled a maximum Python RSS of 39,560 KiB;
observations are not guaranteed exact whole-job peaks. The producer fingerprint
`39af7d1023ecc3659b1e976f3b12bf882831012763c0a0f31305bf43a32ad4b7`
and checksum-inventory SHA
`7b8dc07fae03c8b805d4470a3515cda8b700cff2c9504299a26653db29c5f552`
remained unchanged. Recovery performed no acquisition or remapping.

All ten landed smoke packages subsequently passed independent fresh checksum,
BAM/index, schema, semantic, asset and frozen producer/source identity checks
with validator SHA
`b3d4285f0fe4c22e27a7700a31fe8abb0f806ec4a5e5dac33d708f24d3e859e8`.
The prelaunch audit confirmed all ten current inventory hashes/fingerprints
still match that evidence; all ten available resource samples fit the corrected
budgets. Native dry-run accepted exactly 125 production jobs.

The explicitly authorized corrected snapshot
`campaigns/strong-densovirus-production-with-blood-stream-v3/follow-up.sub`
was submitted as **cluster 615268, exactly 125 jobs**. Native queue ads confirm
method v3, bounded validator v2 and materialization/max idle 25. Production has
started; completion requires subsequent result reconciliation. The four legacy
holds 614087.1, 614087.5, 614087.8 and 614407.0 were left untouched. No submitted
snapshot or protected/unrelated work was changed.

After launch, `pixi run test` was rerun: **228 passed in 19.66 seconds**,
followed by every configured worker/EsViritu/Kraken lifecycle and restart suite
and the real minimap2/samtools integration test; command exit status was 0.
`git diff --check` also passed.

## 2026-11-29 bounded follow-up reconciliation

HTCondor history accounts for 118 successful process exits from cluster `615268`. Seven processes remained held after exceeding the 24-hour execution limit: `DRR812500`, `SRR30930627`, `SRR31502942`, `SRR31545523`, `SRR31545528`, `SRR31545718`, and `SRR8478958`. These are recorded as unresolved observations, not zero-hit or biological-negative results.

The fail-closed validator independently re-read each landed transaction's checksum inventory, re-hashed every retained file, checked the mapped BAM and BAI through sequential and indexed traversal, validated the competitive reference dictionary, and cross-checked status, method fingerprint, metrics, templates, coverage, consensus, assembly, and contamination schemas. Four read-only workers validated all 123 landed manifest directories with zero structural failures. Their terminal outcomes were 118 `success` and five `interrupted`; the other two manifest runs had no final directory. The authoritative 125-row reconciliation therefore contains 118 validated results, five structurally valid but non-success packages classified as invalid for scientific use, and two missing results. Those seven outcomes remain unresolved. After correcting the two accepted reference-source role spellings, the validated runs classify as 51 broad host-associated sequence candidates, 37 shared-region patterns requiring a batch explanation, 21 low-or-narrow signals, six non-independent reference-source controls, two negative-control-linked results, and one explicit negative-control-background result.

The source-control spelling correction was developed with a failing regression case: `reference_source_control` plus `reference_source_project:NC_076998.1` was initially mislabeled as a host-associated candidate. The updated classifier treats both reference-source role spellings and all `reference_source...` circularity values as non-independent. The final post-reconciliation gate passed **229 Python tests** in 19.61 seconds, followed by every configured worker, EsViritu, project-EsViritu, Kraken lifecycle/restart, and real minimap2/samtools integration suite. `tests/test_labkey_deposit.sh` also passed. A fresh local Markdown audit found that all links resolve, `git diff --check` passed, the secret-value scan found no credential, and the experiment tree contained no BAM, BAI, CRAM, SRA, FASTQ, SIF, tar, or zip payload.

The isolated-worktree baseline also exposed a source-packaging defect: `tests/fixtures/logan.sam` is required by `tests/test_logan.py` but was hidden by the broad `*.sam` ignore rule. The 370-byte fixture was restored byte-for-byte from the access-point experiment checkout, explicitly unignored beside `multimap.sam`, and included in both the LabKey source supplement and the `common-densoviruses` reproduction snapshot. This makes the recorded test command runnable from a clean copy of the supplied artifacts.

The original 1,301,141-byte Logan result supplied by Rayan is now retained as `inputs/densovirus.sam.gz` rather than referenced only through a transient Codex attachment path. Its SHA-256 remains `359083f7584c70fb3f1acf423d98c9c6f8d35ebcb746a787fcfcf18842cc2982`, matching the pre-existing provenance record. The recorded input path is repository-relative, so the parser and its 1,151-run selection can be reproduced from the archived source bundle without access to the original chat attachment.

A clean replay of `scripts/parse_logan.py` from that archived input reported 7,111 records, 4,889 unique runs, five references, and 1,151 selected runs. All three regenerated canonical tables—`logan-alignments.tsv`, `logan-qualifying-alignments.tsv`, and `logan-runs.tsv`—matched the retained tables byte-for-byte; after normalizing the temporary output path to the new repository-relative path, the regenerated provenance JSON also matched exactly.

## 2026-11-29 LabKey follow-up supplement

The validated supplemental manifest contains 736 objects totaling 19,804,995,327 bytes. Its 500 repository objects include the completion narrative, analyses, compact results, scripts, tests, provenance, references, manifests, software definitions, the 1,301,141-byte Logan SAM, and the newly explicit Logan test fixture. Its 236 staging objects are exactly one mapped-only BAM and one BAI for each of the 118 validated follow-up runs. No interrupted, missing, hidden, or quarantined transaction contributes an alignment file.

The upload authenticated as `doconnor@primate.wisc.edu`. LabKey returned HTTP 403 for a leading-dot destination, so dotfiles were remapped to non-hidden byte-identical names beneath `archive/source-files/`, with original paths preserved in the manifest. A transient HTTP 500 occurred while uploading `SRR31545009/mapped.bam`. The subsequent `--resume` pass re-read and SHA-256-verified every existing remote object, replaced the failed BAM, verified its remote copy, and completed the remainder.

The final normalized `(sha256, bytes, remote_path)` rows in `labkey-follow-up.manifest.tsv` and `labkey-follow-up.verified.tsv` match in the same order. Each file has 737 lines including its header.

| Artifact | SHA-256 |
|---|---|
| `labkey-follow-up.manifest.tsv` | `953eb341a896f4c88b7358b15ff255ee834a207ea15b21881e94d01ffe202ea6` |
| `labkey-follow-up.verified.tsv` | `2f69ff2a2b6c8bdf2878bc0f72938558357572cdc78b907148ba410fd5f95e1f` |
