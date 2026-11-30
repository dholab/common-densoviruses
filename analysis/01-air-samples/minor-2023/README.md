# Minor et al. (2023) air metagenomes

The supplement reports target-level results from the November 25, 2026 EsViritu batch for [PRJNA950127](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA950127). The [2023 paper](https://doi.org/10.1038/s41598-023-48352-6) describes the original sampling and sequencing. Densovirus calls here come from retrospective analysis.

## Lead preschool sample

Minor et al. list AE0000100A9532 as a preschool air sample collected from February 23 to March 1, 2022. Table 1 reports 8,252,402 reads and detections of human coronavirus NL63 and influenza C virus in the same sample. The NCBI record identifies the run as SRR24010792, BioSample SAMN33976229 and experiment SRX19813630. The library was sequenced on an Oxford Nanopore PromethION. [Minor et al., Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10696062/#Tab1) · [SRA run](https://www.ncbi.nlm.nih.gov/sra/SRR24010792) · [BioSample](https://www.ncbi.nlm.nih.gov/biosample/SAMN33976229)

## Counting runs and interpreting the metrics

The SRA library names identify three no-template controls. The 23 air runs represent 22 BioSamples because SRR24010786 and SRR24010787 share SAMN33976212. EsViritu reported a HuCSFDV1 match in 18 air runs representing 17 BioSamples. It also reported eight reads in control NTC_28210 (SRR24010794), so background or carryover remains a possible explanation for some detections. Counts are across the published runs under this BioProject and do not estimate prevalence.

The run table uses NA when EsViritu returned no target row. It reports read count, covered bases and consensus-to-reference identity for NC_076998.1. Reference breadth is covered bases divided by 4,678. Identity is EsViritu's reported consensus-reference statistic, not a pairwise comparison with the school datasets. SRR24010792 is the air run with the highest reported read count and breadth. Window means describe depth, while the reported covered-base count describes breadth. A positive mean in a window does not imply that every base in that window is covered. The IGV.js panel displays those window means alongside the HuCSFDV1 reference sequence and original target BAM alignments.

## Reproduce the table, plot and tracks

From the repository root with Python 3.11 or later:

```sh
python3 analysis/01-air-samples/minor-2023/report.py report --data docs/07-minor-air/data
```

The [source snapshots](../../../docs/07-minor-air/data) contain the target rows and window values, per-run EsViritu tool metadata, and the SRA RunInfo response. The RunInfo source was retrieved with:

```sh
curl -fLsS --max-time 20 'https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA950127' -o docs/07-minor-air/data/sra-runinfo.csv
```

[snapshot.lungfish-provenance.json](../../../docs/07-minor-air/data/snapshot.lungfish-provenance.json) identifies and hashes the source batch, summaries, windows and Lungfish sidecars. The batch and per-run sidecars remain with the original analysis. [report.lungfish-provenance.json](../../../docs/07-minor-air/data/report.lungfish-provenance.json) records the exact reporting command, runtime, options, and hashes for the data and rendered outputs. IGV.js 2.15.11 renders the bedGraph tracks in the browser.

## Original indexed mappings and sequences

The BAM downloads contain all original alignments to NC_076998.1, including supplementary and secondary records. Read names, bases, qualities, CIGAR strings and tags are preserved. EsViritu reported counts describe primary alignments, so BAM record counts can be larger. The viewer includes the reference bases and original alignments.

The [sequence artifacts](../../../docs/07-minor-air/data/sequences) include existing EsViritu target consensuses, the seven existing school consensuses, reference-projected nucleotide sequences, reference-anchored translations and pairwise comparison tables. The projection summary reports insertions omitted from reference-coordinate comparisons. Identities use jointly callable reference positions. Ambiguities and deletions are excluded from nucleotide denominators. Codons containing gaps or ambiguous bases translate to X and are excluded from amino-acid denominators. The GFF defines NS1 as joined CDS intervals. Translations describe reference-anchored coding potential, with internal stop characters retained, and require interpretation alongside sequence gaps and indels.

Reproduce with Python, Biopython 1.84 and samtools 1.23.1 from the repository root:

```sh
python analysis/01-air-samples/minor-2023/publish_sequences.py /path/to/esviritu-batch-2026-11-25T17-58-54
```

For the lead consensus versus HuCSFDV1, the reference-coordinate comparison found 47 nucleotide differences across 4,640 jointly callable bases (98.9871% identity). Callable amino-acid identities were 98.9437% for NS1, 99.1489% for NS2, 100% for NS3 and 99.7622% for VP. These values use the explicit denominators in the pairwise table and differ from EsViritu's reported identity metric. The table also includes comparisons against every school consensus and reports the callable denominator for each pair.

## Recorded detection workflow

Lungfish 2026.11.17 (14707), dependency set 2026.2, ran EsViritu 1.3.3 on macOS arm64 against viral database v3.2.4. Each imported SRA run was processed as single-end/unpaired reads with quality filtering enabled, 14 threads and retained intermediate outputs. The recorded command for the lead run is reproduced below. Replace INPUT, OUTPUT and DATABASE with the imported FASTQ, desired output directory and v3.2.4 database path.

```sh
EsViritu -r INPUT -s SRR24010792 -o OUTPUT -p unpaired -t 14 -q True --db DATABASE --keep True
```

The [per-run provenance files](../../../docs/07-minor-air/data) preserve the exact recorded arguments, user options, resolved defaults, runtime identity, source FASTQ and database checksums and sizes, output identities, exit status, wall time and captured stderr. The imported lead FASTQ SHA256 is 9a947bc53bce28d027d78cb3940c1728b4a35f467d0344205776431f6140bcfc (2,161,543,266 bytes). The recorded database reference digest is ccc31cec498768ad08a68167627236d6997a41dd9fa154c8b670b03850abbd84. This is the digest recorded for the database reference artifact, and does not establish a checksum for every installed database file.

The captured lead log identifies minimap2 2.31-r1302 and records the mapping invocation below, using the short-read preset on the imported Nanopore reads. INPUT_TRIMMED and SECOND_CLUSTERED_REFERENCES denote the EsViritu intermediate trimmed reads and second-clustered reference FASTA.

```sh
minimap2 -t 14 -a -x sr --secondary=yes --secondary-seq --sam-hit-only --MD -f 10000 -N 100 -p 0.90 -K 50M SECOND_CLUSTERED_REFERENCES INPUT_TRIMMED
```

The captured lead log records fastp filtering from 5,290,110 imported reads to 4,533,621 passing reads and subsequent minimap2 mapping stages. The original publication reports 8,252,402 reads for this sample. The imported FASTQ count differs, so reproducing this analysis exactly requires the recorded imported FASTQ checksum. The preserved stderr is truncated in places, and the provenance leaves some internal defaults unresolved. It therefore documents the executed wrapper configuration without claiming a complete record of every internal mapper setting.

[Coverage plot](../../../docs/07-minor-air/coverage.svg) · [Run table](../../../docs/07-minor-air/data/runs.tsv) · [Interactive viewer](https://dholab.github.io/common-densoviruses/07-minor-air/)

## High-coverage comparison and static BAM view

The [high-coverage summary](../../../docs/07-minor-air/data/sequences/high-coverage-comparisons.md) selects six distinct Minor samples using the exact fraction of reference bases covered (at least 90%). It compares those with all seven September 2025 school consensuses, using the existing reference projections. The matrix and long table include all 78 unique pairs and retain callable denominators in the long table. Reproduce the tables from the committed inputs with:

```sh
python3 analysis/01-air-samples/minor-2023/compare_high_coverage.py
```

The [static BAM view](../../../docs/07-minor-air/lead-bam.svg) was exported using IGV.js 2.15.11 from the original lead BAM and reference. It shows the complete reference interval at 1,400 pixels wide, coverage and strand-colored reads, with a display sampling depth of 1,000 per 100-base window. The adjacent provenance records the exact viewer settings, rendering runtime and input/output hashes.

To reproduce the SVG, serve docs on localhost port 8769 and open the supplement in a Chrome session started with a separate temporary user-data directory and remote debugging on port 9227. Then run:

```sh
node analysis/01-air-samples/minor-2023/export_bam_svg.mjs http://127.0.0.1:8769 http://127.0.0.1:9227
```

IGV read downsampling can vary the displayed read subset across renders. The BAM and coverage data remain the scientific inputs.

## Combined air-sample phylogeny

The [combined tree artifacts](../../../docs/07-minor-air/data/combined-tree) contain the six Minor consensuses selected at at least 90% reference coverage, the seven September 2025 school consensuses and HuCSFDV1. These 14 original sequences were aligned with MAFFT 7.526 (`--auto --thread 1`). IQ-TREE 3.0.1 used GTR+G, 1,000 ultrafast bootstrap replicates, one thread and seed 288239, with the reference used for display rooting. The tree SVG and PNG show the bootstrap consensus topology and branch lengths. This alignment retains insertions and differs from the reference-projected alignment used for pairwise identities.

The complete alignment has 4,702 columns. IQ-TREE reported four columns containing only gaps or ambiguous characters and warned of two near-zero internal branches. Missing or ambiguous sequence and modest support on some internal branches limit precise relationships. School clustering and proximity to earlier air samples provide sequence context without establishing transmission between settings.

Reproduce from the committed consensus FASTA and run table using Python with Biopython 1.84 and matplotlib 3.10.1, plus MAFFT 7.526 and IQ-TREE 3.0.1 on PATH:

```sh
python analysis/01-air-samples/minor-2023/build_combined_tree.py
```

The provenance sidecar records input and output hashes, runtime versions, exact commands, seed, model, exit statuses, wall times and captured stderr. The original school-only tree artifacts remain available in analysis/01-air-samples/vsp/trees.
