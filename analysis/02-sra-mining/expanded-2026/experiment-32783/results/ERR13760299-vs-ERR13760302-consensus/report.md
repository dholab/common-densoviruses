# ERR13760299 versus ERR13760302 consensus comparison

Primary alignments with MAPQ >=20 were compared at bases with Phred quality >=30. A position was called only when both samples had depth >=3 and a major-allele fraction >=0.80. The primary comparison was repeated after coordinate-based duplicate removal with `samtools markdup -r`.

## Result

The viral sequences are extremely similar. In the uncollapsed BAMs, 3,712 reference positions have at least one qualifying base in both samples and 2,870 pass the depth and consensus-fraction thresholds; 2,869 of those 2,870 consensus calls agree. The sole raw-call difference, `NC_076998.1:339 A>G` in `ERR13760302`, is supported by three reads sharing the same alignment start, lies at their final read base, disappears after duplicate collapsing, and loses support under samtools BAQ filtering. It is therefore treated as an alignment/read-end artifact rather than a credible SNP.

After coordinate duplicate removal, 3,684 positions are jointly covered and 2,042 are callable; 2,041 agree. One plausible differentiating SNP remains:

| Position | Reference | ERR13760299 | ERR13760302 | Interpretation |
|---:|:---:|:---|:---|:---|
| `NC_076998.1:1403` | A | G, 81/83 (97.6%) | A, 5/6 (83.3%); G, 1/6 | Probable between-sample difference, provisional because ERR13760302 depth is low |

The uncollapsed pileup at position 1403 similarly shows `ERR13760299` overwhelmingly carrying G and `ERR13760302` carrying six A and two G bases after MAPQ/base-quality/BAQ filtering. The minor G observation in `ERR13760302` could represent within-sample mixture, a sequencing/alignment error, or low-level carryover. Overall, the jointly callable viral sequence is >99.95% identical, with one credible candidate SNP that should be confirmed with more data or an independent library. This comparison evaluates SNPs only, not indels or structural differences.

Machine-readable outputs include `callable-sites.tsv`, `consensus-differences.tsv`, and `summary.json`; the `coordinate-deduplicated-sensitivity/` subdirectory contains the duplicate-collapsed comparison.
