# Experiment 32783 analysis index

Each subdirectory addresses one scientific or operational question. This keeps the experiment overview in `32783.md` short while preserving detailed methods, evidence, and limitations beside the relevant outputs.

| Analysis | Question | Detailed record |
|---|---|---|
| SRA discovery and remapping | Which Logan-positive runs qualify, and how are all reads remapped reproducibly? | [sra-screen](sra-screen/README.md) |
| Ancient-DNA authenticity | Do mapped densovirus molecules show terminal damage consistent with ancient DNA? | [bam-authenticity](bam-authenticity/README.md) |
| Consensus comparison | Are the two samples' covered densovirus sequences distinguishable? | [consensus-comparison](consensus-comparison/README.md) |
| Focused viral screen | Is there evidence for other human viruses in the two priority libraries? | [esviritu](esviritu/README.md) |
| Completed project-wide viral comparison | How do viral density and terminal damage in the priority libraries compare with all 768 runs, and how is LGE evidence transferred? | [esviritu-project](esviritu-project/README.md) |
| Core-nt value-of-information checkpoint | What additional information does Kraken2/core-nt plus Bracken provide, and was a full 768-run survey justified? | [kraken-core-nt-project](kraken-core-nt-project/README.md) |
| Bounded strong-signal follow-up | Which high-support SRA signals survive competitive remapping, controls, duplicate collapse, breadth, divergence, and contamination review? | [strong-densovirus-follow-up](strong-densovirus-follow-up/README.md) |

Generated data tables and compact tool outputs are indexed under [results/](../results/README.md). Large mapped-only BAM and evidence archives remain outside Git and are mirrored to LabKey with checksums.
