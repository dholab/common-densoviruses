# Densovirus consensus comparison

## Question and method

Are the densovirus sequences in `ERR13760299` and `ERR13760302` distinguishable where both samples have adequate evidence? Calls require MAPQ at least 20, base quality at least 30, depth at least three in each sample, and a major-allele fraction of at least 0.80. The primary comparison removes coordinate duplicates; the uncollapsed result and BAQ-aware pileups are retained as sensitivity checks.

## Result

Quality-filtered calls from the two mapped-only BAMs are greater than 99.95% identical across jointly callable positions. After coordinate-based duplicate removal, 2,041 of 2,042 callable positions agree.

One provisional difference remains at `NC_076998.1:1403`: `ERR13760299` carries G in 81 of 83 high-quality deduplicated observations, while `ERR13760302` carries the reference A in 5 of 6 observations and G in one. A raw candidate at position 339 disappears after duplicate collapsing and BAQ review and is treated as a read-end artifact.

The complete method, thresholds, pileup evidence, and machine-readable outputs are in the [consensus-comparison report](../../results/ERR13760299-vs-ERR13760302-consensus/report.md).

## Interpretation

The data support near identity over jointly covered sequence. Position 1403 is a candidate difference, not a secure strain-defining SNP, because the lower-depth sample has only six deduplicated observations. The retained mapped-only BAMs, rather than the compact consensus table alone, are the evidence authority for future reanalysis.
