# ERR13760302 priority remapping and BAM-native authenticity screen

## Question and scope

`ERR13760302` is the only other run from BioProject `PRJEB76548` among the 1,151 Logan-qualified runs. It was elevated into a one-run CHTC campaign to test whether full-read minimap2 mapping confirms the single 316-base Logan hit and whether any resulting viral reads have terminal damage consistent with ancient DNA.

The primary screen uses the same rules as the earlier `ERR13760299` screen: primary alignments with MAPQ >=20, molecular orientation normalization, and exclusion of soft- or hard-clipped molecular ends from the corresponding terminal calculation. A coordinate-deduplicated sensitivity screen was also run because the published ancient-DNA pipeline removed duplicates before estimating damage. The original staged BAM was not altered.

## Mapping result

Minimap2 found 595 distinct mapped reads, all primary alignments to `NC_076998.1`. This confirms that the Logan hit identified a real run of interest but substantially understated its read-level support.

- 440 primary alignments pass MAPQ >=20; 352 pass MAPQ >=30 and 165 have MAPQ 60.
- These reads cover 3,712 of 4,678 reference bases (79.35%) at 6.51x mean depth; median depth is 5x and maximum depth is 37x.
- Strand balance is reasonable: 241 forward and 199 reverse MAPQ >=20 alignments.
- 269 of 440 included alignments (61.1%) have edit distance zero.
- All reads are 76 bases long. Mean aligned length is 69.2 bases and 247 reads (56.1%) align across all 76 bases.

This is genome-wide densovirus evidence rather than a lone conserved-locus alignment. The mapped fraction remains small: 595 of 16,156,145 reads, or approximately 36.8 mapped reads per million input reads.

## Terminal damage result

Unlike `ERR13760299`, this sample has no first-position damage calls:

| Signal | First terminal base | Pooled positions 2-10 |
|---|---:|---:|
| 5-prime C-to-T | 0/76 (0%) | 3/695 (0.43%) |
| 3-prime G-to-A | 0/30 (0%) | 3/432 (0.69%) |

The coordinate-deduplicated sensitivity screen retained 196 MAPQ >=20 alignments and again found no first-position damage: 0/39 5-prime C-to-T opportunities and 0/11 3-prime G-to-A opportunities.

Therefore, `ERR13760302` provides no positive terminal-damage evidence for an ancient viral origin. This contrasts with the strong first-base peaks in `ERR13760299`. The negative result is not definitive because the relevant opportunity counts are modest and partial UDG treatment intentionally reduces damage away from the outermost bases.

## Relationship to ERR13760299

The two samples share the same BioProject, ENA submission, targeted-capture strategy, instrument, and naming structure. Their viral depth profiles across `NC_076998.1` have Pearson correlation 0.72. Of the 216 unique MAPQ >=20 viral sequences in `ERR13760302`, 99 also occur in `ERR13760299`; 219 of 440 individual high-quality alignments share an exact reference coordinate, CIGAR, and sequence with an alignment in `ERR13760299`.

Those overlaps are compatible with a common viral sequence and shared capture/mappability biases, but they are not proof of index hopping: a small 4.7-kb reference and the very high depth in `ERR13760299` make coincident reference-identical reads likely. Together with the absent damage peak in `ERR13760302`, the result raises the priority of examining project controls and additional libraries before attributing either signal to infection of an ancient individual.

A quality-filtered consensus comparison found the viral sequences to be >99.95% identical across jointly callable positions. One probable differentiating SNP occurs at `NC_076998.1:1403`: `ERR13760299` is overwhelmingly G, while `ERR13760302` is predominantly the reference A allele at low depth. See the [consensus-comparison report](../ERR13760299-vs-ERR13760302-consensus/report.md).

## Reproducibility

- Priority HTCondor cluster: `593389`
- Input reads: 16,156,145 single-end reads
- Staged BAM: `/staging/groups/oconnor_group/32783/ERR13760302.mapped.bam`
- BAM SHA-256: `1750caf09092d0f42fd7720dc1ba1604d1b41be4275a9f9f056e39f0ffce94eb`
- Exact combined-reference SHA-256: `86d01e42cf48e777e2a1e1b14479c88cfcac6f8e4edf16a01ffe5069653039f9`
- Container SHA-256: `7daba423721877c1b896f0e3bb391cd2eacea1709fb627637f1eb5d3377a91b3`

The primary machine-readable outputs are `summary.json`, `terminal-substitutions.tsv`, `distributions.tsv`, and `coverage.tsv` in this directory. The `coordinate-deduplicated-sensitivity/` subdirectory contains the same aggregate outputs after temporary `samtools markdup -r` processing; the temporary BAM was deleted after analysis.
