# EsViritu dual-pass viral screen

## Question

Do `ERR13760299` and `ERR13760302` contain evidence for viruses other than the densovirus that motivated their selection?

## Methods

Each single-end library was analyzed with EsViritu 1.3.4 and Virus Pathogen Database v3.2.4 in two passes:

1. `sensitivity`: no host/spike-in subtraction and no quality filtering.
2. `host_filtered`: reads mapping to T2T-CHM13v2.0 or PhiX were removed before viral mapping; quality filtering remained disabled.

Both passes used the short-read minimap2 preset, a minimum aligned length of 70 nt for the 76-nt reads, four CPUs, no EsViritu deduplication, species threshold 0.90, and subspecies threshold 0.95. Consequently, the reported read counts are EsViritu supporting assignments, not unique read names or duplicate-collapsed molecule counts. The Apptainer image, database, filter FASTA, and CA/SRA Toolkit dependencies are checksum-pinned. Cluster `593410` generated the final corrected result archives after cluster `593405` exposed an archive-selection incompatibility with BusyBox `find`. Both final jobs exited zero; `ERR13760302` peaked at 14,649 MB, validating the revised 16 GB allocation.

The TSV, FASTA, YAML, JSON, HTML, manifest, and log outputs passed checksum and content validation. No BAM, SAM, CRAM, SRA, or FASTQ files were retained in the archives or repository. EsViritu's optional interactive HTML report was not created because optional R reporting packages were absent; the scientific tables and consensus FASTAs completed normally. The included HTML files are fastp reports.

## Results

The host-filtered pass gives the most useful specificity check:

| Sample | EsViritu assignment | Supporting read assignments | Covered bases / assembly | Breadth | Mean read identity | Interpretation |
|---|---|---:|---:|---:|---:|---|
| `ERR13760299` | Human CSF-associated densovirus (`NC_076998.1`) | 37,786 | 4,641 / 4,678 | 99.21% | 98.96% | Strong, genome-wide signal |
| `ERR13760302` | Human CSF-associated densovirus (`NC_076998.1`) | 306 | 3,336 / 4,678 | 71.31% | 98.98% | Strong lower-depth, genome-wide signal |
| `ERR13760299` | Sewage-associated gemycircularvirus 1 | 88 | 1,345 / 2,234 | 60.21% | 96.58% | Substantial sequence evidence, but not evidence of human infection |
| `ERR13760302` | Sewage-associated gemycircularvirus 1 | 2 | 76 / 2,234 | 3.40% | 97.37% | Insufficient |
| `ERR13760299` / `ERR13760302` | macacine betaherpesvirus 9 | 86 / 89 | 163 / 162 bases of 137,448 | ~0.12% | 89.57% / 89.95% | Two narrow loci; not credible infection evidence |
| `ERR13760299` / `ERR13760302` | avian orthoavulavirus 1 | 405 / 167 | 92 / 88 bases of 15,369 | ~0.60% | 91.80% / 90.16% | Single narrow locus; not credible infection evidence |
| `ERR13760299` | Torque teno hominid virus 2 | 1 | 70 / 2,918 | 2.40% | 100% | Single read; insufficient |
| `ERR13760299` | High Island virus | 3 | 76 / 17,705 | 0.43% | 98.68% | Single narrow locus; insufficient |

Five sensitivity-pass reads assigned to Ngari virus in `ERR13760302` disappear after host/PhiX filtering. All other assignments survive, although the macacine betaherpesvirus count falls from 147 to 86 in `ERR13760299` and from 200 to 89 in `ERR13760302`.

## Interpretation

The densovirus is the only virus with strong, distributed evidence in both samples. EsViritu confirms the earlier targeted remapping while independently demonstrating that the signal is not a tiny conserved-locus pileup.

The gemycircularvirus signal in `ERR13760299` is the only non-densovirus call with appreciable breadth. Its reference is sewage-associated, and the ancient-human 1240k capture libraries are not unbiased metagenomes; this observation could represent environmental DNA, reagent or library contamination, or off-target capture. It should not be called a human infection without independent remapping, damage analysis, and batch/control comparison.

The remaining calls are confined to 70–163 covered bases despite apparently large read counts in some cases. Such highly concentrated coverage is compatible with cross-mapping, repeated captured fragments, conserved sequence, or host-related artifacts and does not support coinfection. Overall, this screen finds no convincing evidence for another human viral infection.

## Outputs

- [Four-pass normalized table](../../results/esviritu/four-pass-summary.tsv)
- [Sensitivity versus host-filter comparison](../../results/esviritu/candidate-validation.tsv)
- [Compact raw outputs and provenance](../../results/esviritu/README.md)

EsViritu does not assess terminal deamination. Ancient origin must be evaluated separately with the BAM-native authenticity workflow, and neither sequence detection nor ancient-like damage alone proves infection of the sampled individual.
