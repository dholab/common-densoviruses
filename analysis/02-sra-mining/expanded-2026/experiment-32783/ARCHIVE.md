# Archival record

This file explains what must survive beyond the active CHTC staging area and how to verify it. Use [32783.md](32783.md) for the scientific overview and [VERIFICATION.md](VERIFICATION.md) for execution evidence.

## Two complementary records

Git is the source and interpretation record. It contains code, tests, frozen manifests, database and container identities, compact result tables, and Markdown. It intentionally excludes BAM, SRA, FASTQ, SIF, database, and tar archives. Mapped-only BAM/BAI evidence is retained in LabKey rather than Git.

LabKey `@files` is the durable evidence archive. The deposit is driven by `labkey-deposit.manifest.tsv`, whose columns are SHA-256, byte count, source root, source path, and destination path. `labkey-deposit.verified.tsv` is written only after every uploaded object has been downloaded as a stream and its SHA-256 has matched. The deposit script rejects symlinks, path traversal, duplicate destinations, changed source bytes, and secret-like filenames.

## Retained data classes

| Data class | Why it is retained | LabKey location |
|---|---|---|
| Navigable Markdown tree | Human-readable methods, decisions, interpretations, and links | paths matching this repository |
| Git source snapshot | Exact executable and documentation state independent of GitHub availability | `archive/source/` |
| Mapped-only densovirus outputs | Reanalysis without downloading full SRA inputs | `archive/densovirus-mapped/` |
| EsViritu per-pass packages | Native LGE inputs, including mapped evidence for detected viruses | `archive/esviritu-lge/` |
| Full EsViritu damage matrix | Audit trail behind the compact damage summaries | `archive/esviritu-damage/` |
| Validated core-nt packages | Original Kraken/Bracken evidence for the bounded 48-run checkpoint and positive smoke | `archive/kraken-core-nt/` |
| Runtime images | Bit-reproducible execution where redistribution is practical | `archive/containers/` |
| Strong-signal mapped alignments | Reader inspection and reanalysis of validated competitive mappings without retaining raw reads | `archive/strong-densovirus-follow-up/runs/` |

## Deposit packaging decisions

- Repository files are uploaded at their experiment-relative paths so `32783.md` and every local link remain navigable in the `@files` webpart.
- The 5,755 mapped-only densovirus transaction files are bundled into one tar.gz. This retains BAMs, indexes, metrics, status, and original checksum sidecars without creating thousands of LabKey objects.
- The 1,536 EsViritu archives remain separate because each run/pass tar.gz is a native LGE transfer unit. Their compact reconciliation table replaces thousands of separate status/checksum uploads; the WebDAV manifest independently records the hash of every tar.gz.
- The complete EsViritu damage matrix is gzip-compressed as one archival table; its compact deterministic summaries remain directly readable in Git and LabKey.
- The 48 production core-nt packages and one positive-smoke package remain separate evidence units. Their full all-taxa summary is archived, while the compact per-run and viral tables remain directly readable.
- Only the final active densovirus, EsViritu, and Kraken2 2.1.5 runtime images are retained. Failed or superseded Kraken images are identified in the historical record but are not copied into the durable payload.
- A Git archive of the final experiment commit provides a single-file source snapshot in addition to the navigable files.

The approximately 340-GB core-nt database is not copied into the experiment archive. Its release, required files, byte sizes, and SHA-256 values are frozen in `provenance/core-nt-20251015-database-lock.json`; the source remains the shared experiment-32740 database. Raw SRA and FASTQ files are also excluded because they are public inputs identified by accession and were intentionally temporary.

## Recovery order

1. Read `32783.md`, then the analysis-specific record for the question of interest.
2. Verify the desired LabKey object against `labkey-deposit.verified.tsv`.
3. Use the Git source snapshot or the current repository checkout with the frozen manifest and method record.
4. For core-nt regeneration, restore or obtain the exact database files named in the database lock before running the workflow.
5. Treat compact tables as indexes and interpretations; use the retained BAM or evidence package for any new biological claim.

Credentials are never part of either record. WebDAV authentication is read from an external environment file at transfer time.

## Completed deposit

The primary deposit completed on 2026-11-02 with 1,894 objects totaling 15,167,302,909 bytes. `labkey-deposit.manifest.tsv` has SHA-256 `199626d2a17579c66c3af96a3c3192bcb085126fbacedeb3a0ec514a6d0bfd72`; its normalized object set is byte-for-byte identical to `labkey-deposit.verified.tsv`, whose SHA-256 is `9fcef6217a1d1b140df080d1017d42e7c23d7ca2df6f75f21bea4c7fdb3b92c3`.

LabKey rejected `.ini` and `.sh` destination suffixes with HTTP 403. Their original source paths and hashes remain explicit in the manifest, while their remote destinations use `archive/source-files/pytest.ini.txt` and `archive/source-files/<original-path>.txt`. No source content was transformed. The transfer's `--resume` mode reuses an existing object only after streaming its complete remote bytes through the expected SHA-256 check.

## 2026-11-29 follow-up supplement

The supplemental deposit updates the navigable experiment tree with the bounded strong-signal analysis, corrected source-control classification, compact reconciliation tables, completion summary, original Logan SAM, current scripts/tests/provenance, and final validated mapped-only BAM/BAI files. Raw SRA/FASTQ inputs, hidden or quarantined transactions, interrupted packages, template tables, runtime images, databases, caches, and scheduler logs are excluded.

The final manifest contains 736 objects totaling 19,804,995,327 bytes: 500 repository/source objects plus 118 BAMs and 118 indexes. Every remote object was streamed through SHA-256 verification, and the normalized manifest and verification ledger match exactly. The manifest SHA-256 is `953eb341a896f4c88b7358b15ff255ee834a207ea15b21881e94d01ffe202ea6`; the verified-ledger SHA-256 is `2f69ff2a2b6c8bdf2878bc0f72938558357572cdc78b907148ba410fd5f95e1f`.

LabKey also rejected a leading-dot destination with HTTP 403. Dotfiles therefore use non-hidden byte-identical paths such as `archive/source-files/dot-gitignore.txt`, while the manifest retains the original source path. A transient HTTP 500 on `SRR31545009/mapped.bam` was recovered with `--resume`; resume re-read and verified the complete remote prefix, replaced the failed object, and then completed the remaining uploads.
