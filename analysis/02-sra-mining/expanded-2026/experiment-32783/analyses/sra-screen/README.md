# SRA discovery and CHTC remapping

The Logan SAM contains 4,889 unique SRA runs. Applying the preregistered thresholds of at least 200 aligned bases and MAPQ at least 20 selects 1,151 unique runs across the five densovirus references. The earlier count of 602 represented `NC_076998.1` alone.

The workflow downloads one run per execute job, converts it to FASTQ in local scratch, maps all reads against the combined five-reference FASTA, and retains mapped primary, secondary, and supplementary alignments. Full SRA and FASTQ inputs are removed before the job exits. Mapped-only BAMs, indexes, checksums, metrics, and status files are written atomically to `/staging/groups/oconnor_group/32783`; large binary objects are not returned to or committed from the access point.

Key outputs:

- [Expanded SRA metadata table](../../results/sra-densovirus-metadata.tsv)
- [Mapped-read counts for every Logan-qualified run](../../results/logan-mapped-read-counts.tsv)
- [Readable metadata summary](../../results/sra-densovirus-metadata.md)
- [Experiment verification record](../../VERIFICATION.md)
- Campaign definitions under `campaigns/smoke/` and `campaigns/production/`

## Final campaign result

Smoke cluster `593383` completed all six jobs. Production cluster `593398` produced the main body of results, and bounded recovery cluster `593417` reran 76 unresolved jobs after correcting SRA Toolkit disk preflight/layout handling and increasing scratch requests from observed base counts. All 76 recovery jobs exited 0. The last production run, `SRR31980955`, also exited 0 after its scratch request was raised to 1,553,553,400 KiB.

Fail-closed reconciliation checks status, reference and BAM checksums, BAM/index presence, and metrics for every selected run. It validates all 1,151: 1,147 `complete` and four `zero_hit`, with zero failed, invalid, or pending runs. The zero-hit runs are `ERR12370371`, `ERR12370372`, `ERR12370373`, and `ERR12370374`.

## Mapped-read count table

`results/logan-mapped-read-counts.tsv` is a compact 16-column projection of the canonical expanded metadata table, sorted by descending mapped-template count and then accession. Its 1,151 rows are the runs selected from the original Logan SAM by at least 200 aligned bases and MAPQ at least 20 across the five references. The counts are from subsequent full-read minimap2 remapping, not from the Logan candidate alignments themselves.

The primary count is `distinct_mapped_templates`: a single-end read counts once, and paired mates share one normalized template identity. `alignment_records` includes retained primary, secondary, and supplementary alignments, so it can exceed the distinct-template count. Per-reference template counts can overlap when the same template maps to more than one densovirus reference. Across the final validated scope there are 1,588,310 distinct mapped templates and 2,436,986 retained alignment records; 1,147 runs have at least one mapped template and four are valid zero-hit results.

The table was generated on 2026-10-25 from `results/sra-densovirus-metadata.tsv` (SHA-256 `a77e468c5d096dc776a4a5fe88408b76a69428902c2d882cea55eb028b59756a`) and has SHA-256 `101a63ec5a2b6cf92da3d57a7d09c451131cdaf730e07d61a4a16a8ec05dd157`. `results/reconciliation.tsv` remains the validation authority and the expanded metadata table remains the canonical full table.
