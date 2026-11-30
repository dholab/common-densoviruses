# Bounded Kraken2/core-nt and Bracken checkpoint

## Question

Would a broad nucleotide classifier reveal a plausible virus in the ancient-DNA project that the completed EsViritu screen missed, and is `ERR13760299` unusual relative to other project libraries?

This is an orthogonal screen, not a replacement for direct alignment. The 76-nt libraries were enriched with the human 1240K capture panel, so Kraken/Bracken proportions are conditional on capture and shared k-mers. They are not metagenomic abundance, viral load, prevalence, proof of infection, genome breadth, or molecular age.

## Frozen method

- Scope manifest: `manifests/prjeb76548-runs.tsv`, 768 runs from 732 BioSamples, SHA-256 `96f8efa3835d206e52fb2b547b3eedc6132beb5eebab4af78b2e3b5eb38b1dbd`.
- Database: core-nt release `20251015`; exact required-file identities are in `provenance/core-nt-20251015-database-lock.json` (lock SHA-256 `04d07434741c06bece5666f149a61995e8efb5ef98f5891bb0e4e0fe023f3654`). The shared approximately 340-GB database is read-only and is not duplicated into this archive.
- Runtime: Kraken2 2.1.5, Bracken package 3.1 (`bracken` reports v3.0.1), and SRA Toolkit 3.4.1 in container SHA-256 `577463de2bd1dc1567f99939ccf4687a337c05c838d37c8eec47fccf81648939`.
- Kraken parameters: `--confidence 0.2 --minimum-hit-groups 2`.
- Bracken parameters: 75-nt model, species rank, threshold 1.
- Method ID: `b0b7e320689e43c2e58beb09523af0416a73a63336baacfe4ca5b392594f9b50`.

Runs were deterministically assigned to 32 base-balanced shards of 24. Each execute job copies and verifies the database once, then handles its 24 runs sequentially. Each run downloads into execute-local scratch, converts to one FASTQ, classifies, packages the Kraken per-read output/report plus Bracken report and provenance, validates internal and external checksums, publishes status last, and removes SRA, FASTQ, and copied database files. Restart skips a run only after the archive/checksum/status transaction independently revalidates.

## Why the full 768-run survey was stopped

After the positive smoke and first 24-run production shard succeeded, three reviewers considered the metagenomic, ancient-DNA, and experimental-design value of the remaining work. They agreed on a 48-run production checkpoint plus the independently validated positive smoke, then stopping before shards 003–032.

The decision was based on four facts:

1. EsViritu already provides the complete 768-run cohort comparison with retained alignments.
2. Core-nt results in these captured short reads are dominated by human sequence and recurring shared-k-mer assignments, so another 720 classifications have low marginal interpretive value.
3. Each shard requires a verified approximately 340-GB database copy and a scarce high-memory execute slot.
4. The scientific question can be answered by testing whether any core-nt-only candidate in a bounded comparison survives direct competitive remapping and authenticity review.

This is a deliberate stopping rule, not a failed or incomplete campaign. Additional core-nt work is justified only if a candidate first shows distributed reference breadth, independent molecules after deduplication, a coherent batch distribution, and an ancient-DNA authenticity signal. A targeted tranche is preferred to automatically resuming all remaining shards.

## Final checkpoint result

The retained checkpoint contains 48 validated production runs (shards 001 and 002) plus the independent `ERR13760299` smoke package. The 768-row [reconciliation table](../../results/kraken-core-nt-project/reconciliation.tsv) preserves raw transaction state and separately labels 48 `included_in_checkpoint` rows and 720 `not_run_by_design` rows. The latter lack result transactions because shards 003–032 were intentionally not run; they are neither negative samples nor zero detections.

For `ERR13760299`, 10,399,663 of 11,865,373 reads classify (87.65%). Bracken assigns 8,932,122 reads to the human clade (75.28% of input) and 1,138,547 to the viral clade (9.60%). It assigns 69,368 reads (0.585% of input) to `Iteradensovirus incertum2`, independently corroborating the direct minimap2 and EsViritu densovirus result.

The same package also reports large bacteriophage calls and smaller coronavirus and lentivirus calls. Their recurrence across other 1240K libraries, implausible magnitude, and lack of EsViritu corroboration make shared-k-mer assignment, capture-conditioned human cross-mapping, and Bracken redistribution more plausible than infection. No core-nt-only virus crossed the evidence threshold for a new biological claim.

Across the 48 production packages, the median classified, human, and viral fractions are 84.40%, 77.88%, and 1.51% of input reads, respectively. `ERR13760299` is not unusual in human fraction (75.28%; rank 29 of 49 in descending order), but its 9.60% viral fraction ranks eighth. That high viral fraction is not specific evidence by itself: phage and shared-k-mer assignments dominate it. The informative feature is that `Iteradensovirus incertum2` occurs only in `ERR13760299` and agrees with direct minimap2 mapping and EsViritu.

The systematic-artifact pattern is strong. `Betacoronavirus pandemicum` and `Lentivirus pum` appear in all 49 retained packages; a generic caudovirus label also appears in all 49. HBV (`Orthohepadnavirus hominoidei`) occurs in five retained packages, and the same virus appears in the sparse cohort-wide EsViritu results. It therefore remains a targeted follow-up candidate rather than a cohort prevalence result.

The largest nominal human-virus core-nt-only outlier is `Simplexvirus humanalpha1` in `ERR13759674`: the Bracken report assigns 116,724 reads (0.721% of input). The underlying Kraken report contains 1,280 reads in that clade and zero reads assigned directly to the species; Bracken redistributed 115,444 additional reads. EsViritu does not report HSV-1 in this run. The signal therefore requires direct competitive remapping, breadth, deduplication, and damage review before biological interpretation. It does not justify automatically classifying the remaining 720 runs.

Compact per-run human, viral, and classified fractions are in [run-summary.tsv](../../results/kraken-core-nt-project/run-summary.tsv). The lineage-aware [viral-summary.tsv](../../results/kraken-core-nt-project/viral-summary.tsv) retains every viral report row for the 49 packages. The much larger all-taxa table and original evidence packages are retained in LabKey rather than Git.

## Interpretation rules

- A Kraken/Bracken name is a hypothesis until direct competitive mapping demonstrates reference breadth and sequence specificity.
- PCR duplicates must be collapsed before counting independent ancient molecules.
- Terminal C-to-T/G-to-A enrichment can support ancient-like molecules but cannot establish host infection.
- Run counts describe libraries; sample prevalence must use 732 BioSamples and account for repeated runs.
- Capture-conditioned fractions can be compared within this project under the frozen method, but not read as ordinary taxonomic abundance.

## Historical failures worth preserving

Early smoke attempts established operational constraints that remain encoded in tests: the database must be copied to local scratch rather than queried over Ceph; file hashing must stream rather than load the database into memory; the runtime must include the correct CA bundle and Kraken shared libraries; stale status markers must be quarantined; and acquisition failures must remain retryable without turning absent output into a zero. Detailed cluster identifiers, checks, and resource evidence are in [VERIFICATION.md](../../VERIFICATION.md) and the [runbook](../../core/RUNBOOK.md).
