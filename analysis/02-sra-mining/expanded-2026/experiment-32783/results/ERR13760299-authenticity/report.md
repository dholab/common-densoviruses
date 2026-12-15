# ERR13760299 BAM-native authenticity screen

## Question and scope

Does the `NC_076998.1` signal in ancient-human targeted-capture run `ERR13760299` have molecular features consistent with ancient DNA rather than an ordinary modern contaminant?

This exploratory screen uses only the mapped-only BAM already produced for `ERR13760299`. It does not analyze other runs, extraction blanks, capture controls, or batch controls. Primary alignments with MAPQ >=20 are used for the main summaries. Soft- or hard-clipped molecular ends are excluded from the corresponding terminal-damage calculation.

## Result

The reads show a pronounced, orientation-correct terminal damage pattern:

| Signal | First terminal base | Pooled positions 2-10 | Enrichment |
|---|---:|---:|---:|
| 5-prime C-to-T | 265/10,219 (2.59%) | 423/93,413 (0.45%) | 5.7-fold |
| 3-prime G-to-A | 235/5,264 (4.46%) | 360/50,035 (0.72%) | 6.2-fold |

The first-position damage calls are not low-quality sequencing calls: their mean base qualities are Q31.98 for 5-prime C-to-T and Q40.29 for 3-prime G-to-A, essentially the same as all corresponding opportunities (Q31.94 and Q40.43). At position 1, the expected damage substitution accounts for 265 of 310 C mismatches at the 5-prime end (85.5%) and 235 of 276 G mismatches at the 3-prime end (85.1%). The sharp first-base peak followed by a much lower interior frequency is qualitatively consistent with a partial-UDG ancient-DNA library.

This is strong evidence that the viral alignments derive from damaged, ancient-like molecules rather than from a few spurious alignments or simple low-quality sequencing errors. It is not, by itself, proof that the ancient individual was infected. Ancient environmental DNA, cross-sample carryover from another ancient library, or laboratory contamination involving already-damaged molecules remain possible without project controls and batch comparisons.

## Supporting observations

- 55,635 primary alignments pass MAPQ >=20; 45,178 pass MAPQ >=30 and 21,026 have MAPQ 60.
- The retained reads cover 4,642 of 4,678 `NC_076998.1` bases (99.23%) at mean depth 819.8x. Median depth is 837x and maximum depth is 3,173x. This is genome-wide evidence, not a small conserved-locus pileup.
- Strand balance is close: 28,025 forward and 27,610 reverse alignments.
- 35,517 of 55,635 included alignments (63.8%) have edit distance zero.
- Every included read is 76 bases long, reflecting the sequencing run length. Mean aligned length is 68.9 bases; 53.2% align across all 76 bases. These data therefore do not provide an unbiased ancient-fragment length distribution.
- The aligner soft-clipped 392,813 bases. After excluding clipped physical termini, 55,186 alignments remain eligible at the 5-prime end and 30,197 at the 3-prime end. The lower 3-prime eligibility and elevated non-damage substitutions at that end warrant caution about alignment-edge effects, although the damage-type substitutions remain strongly dominant and high-quality.
- All 55,635 included alignments have unique read names. This excludes repeated SAM records but is not a PCR-duplicate estimate because there are no molecular barcodes and the remapped BAM was not duplicate-marked.

## Project context

The complete ENA project `PRJEB76548` contains 768 runs. Two occur among the 1,151 Logan-qualified experiment runs: `ERR13760299` (`MLE002`) and `ERR13760302` (`MLE005`). The latter had only one qualifying Logan alignment (316 aligned bases, MAPQ 60) at the time of this single-sample screen. It was subsequently remapped and analyzed separately in [the ERR13760302 report](../ERR13760302-authenticity/report.md).

## Reproducibility

Input:

- `/staging/groups/oconnor_group/32783/ERR13760299.mapped.bam`
- BAM SHA-256: `a5cf152d3ccd375b5eb18a8e91ddcb4cd0f6701f2144fa69ee572be31aaeab92`
- Exact combined reference: `references/densovirus.fasta`
- Filters: primary alignments only; MAPQ >=20; first/last ten aligned bases; clipped molecular ends excluded

Command:

```bash
PYTHONPATH=/work/experiments/2026/32783/src apptainer exec \
  -B /home/dhoconno/dho_experiments:/work -B /staging:/staging \
  /staging/groups/oconnor_group/32783/container/densovirus-sra-32783.sif \
  python /work/experiments/2026/32783/scripts/screen_bam_authenticity.py \
  --bam /staging/groups/oconnor_group/32783/ERR13760299.mapped.bam \
  --reference /work/experiments/2026/32783/references/densovirus.fasta \
  --output-dir /work/experiments/2026/32783/results/ERR13760299-authenticity \
  --minimum-mapq 20 --terminal-positions 10
```

Machine-readable outputs are `summary.json`, `terminal-substitutions.tsv`, `distributions.tsv`, and `coverage.tsv` in this directory.
