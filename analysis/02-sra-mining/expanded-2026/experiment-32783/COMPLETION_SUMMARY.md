# Experiment 32783 completion summary

## Lay summary

This experiment searched public sequencing studies for genetic material related to five densoviruses previously reported in people or human environments. An updated Logan search supplied by Rayan Chikhi identified 1,151 datasets worth checking. We downloaded each complete public dataset, remapped its reads, and kept only compact mapped evidence rather than the very large original files. This confirmed that related densovirus sequences recur in human, other-mammal, arthropod, air, dust, and laboratory-control samples.

Some findings are strong enough to deserve focused follow-up, but none proves infection. One ancient-human library contained near-complete HuCSFDV1-like coverage and the chemical damage pattern expected for old DNA; that argues against an ordinary modern contaminant, but the material could still have come from the ancient environment or another library. A 125-dataset follow-up also showed why caution is necessary: broad signals occurred in controls, one blank contained densovirus material, two mouse-cell results were linked to that blank, and 37 plasma datasets shared the same narrow region in a pattern more suggestive of a batch or assay effect than separate infections.

The planned discovery and validation work is complete. Of the 125 follow-up datasets, 118 have validated results and seven remain unresolved after exceeding the 24-hour computing limit; unresolved runs are not counted as negative. There is now enough evidence to add the expanded analysis to `common-densoviruses` as a reproducible sequence-association study, provided the repository preserves these limits and does not claim human or mammalian infection without direct evidence of replication, tropism, or immune response.

## Purpose

This experiment expanded an earlier search of the Sequence Read Archive (SRA) for reads related to human- and mammal-associated densoviruses. Rayan Chikhi supplied an updated Logan search against five reference sequences: HuCSFDV1 (`NC_076998.1`), the Belgian creche densovirus (`PQ335166.1`), the Cameroonian plasma densovirus (`OQ835745.1`), and partial sequences reported from Brazilian (`MN968058.1`) and Tanzanian (`MN687954.1`) plasma. Logan was used only as a discovery tool. Candidate runs were subsequently downloaded and remapped from their complete public read sets.

The prespecified filter of at least 200 aligned bases and MAPQ at least 20 retained 1,151 unique SRA runs across the five references. The earlier estimate of 602 applied only to `NC_076998.1`. All 1,151 runs were processed on CHTC execute nodes with a checksum-pinned Apptainer workflow. Full SRA and FASTQ files were temporary; the retained evidence consists of mapped-only BAM/BAI files, metrics, checksums, compact tables, scripts, manifests, and provenance.

## Completed analyses

1. **Full-read competitive remapping:** 1,147 runs contained mapped templates and four were validated zero-hit outcomes after complete-read remapping.
2. **Ancient-DNA case study:** two libraries from ancient-human project `PRJEB76548` contained HuCSFDV1-like reads. `ERR13760299` was the clear outlier, with genome-wide high-depth support and terminal substitutions characteristic of damaged ancient DNA. `ERR13760302` contained a much shallower but closely related signal.
3. **Project-wide viral comparison:** all 768 runs in `PRJEB76548` were screened twice with EsViritu. All 1,536 expected run/pass entries reconciled: 1,534 completed result packages and two valid no-hit entries.
4. **Orthogonal classification checkpoint:** direct mapping and Kraken2/core-nt both supported the densovirus assignment in `ERR13760299`. Core-nt processing was deliberately stopped after 48 production runs plus the positive smoke because the additional 720 classifications had low expected interpretive value in short, human-capture-enriched libraries.
5. **Strong-signal follow-up:** a frozen panel of 125 runs was selected for competitive mapping against the five focal references, broader densovirus competitors, bounded mammalian and arthropod markers, and adapter/vector sequences. The panel included human and nonhuman mammal candidates, complete project context for four selected projects, reference-source controls, arthropod and environmental controls, and an explicit no-input control.

## Main scientific findings

`ERR13760299` contained 35,403 distinct host-filtered densovirus templates in the project-wide EsViritu analysis, compared with 287 in `ERR13760302` and two in `ERR13760301`. Its densovirus reads had 68 canonical first-position changes among 1,925 opportunities, versus 40 among 7,600 opportunities at positions 2–5 (6.71-fold enrichment; one-sided Fisher `p=2.74×10⁻²²`). Direct mapping covered 4,642 of 4,678 HuCSFDV1 bases. These observations support ancient-like HuCSFDV1-related molecules and argue against an ordinary modern contaminant, but they do not establish that the ancient individual was infected. Ancient environmental material, capture-related cross-mapping, or transfer from another ancient library remain possible.

The two ancient-library densovirus consensuses were more than 99.95% identical across jointly callable positions. One candidate difference at `NC_076998.1:1403` survived coordinate deduplication, but the lower-depth sample had only six supporting observations and the site is not treated as a secure strain-defining variant.

The 125-run strong-signal follow-up produced 118 successful result transactions; seven runs exceeded the 24-hour execution limit and remain unresolved rather than negative. Among the validated runs, the conservative evidence labels were:

- 51 `host_associated_sequence_candidate` results with broad support from multiple deduplicated templates;
- 37 plasma-extracellular-vesicle runs showing the same restricted `PQ335166.1` region, a pattern requiring a batch, assay, reagent, or shared-sequence explanation;
- 21 low- or narrow-support sequence signals;
- six reference-source controls that are not independent confirmation;
- two mouse embryonic-stem-cell runs linked to the no-input control by shared fragments or near-identical callable sequence; and
- one no-input control containing densovirus background.

The broad-support label is deliberately descriptive, not a diagnosis of infection. It includes signals from human and nonhuman mammal specimens but also from arthropod, air, dust, and assay controls. The strongest human-associated candidates merit study-specific follow-up, while the control results demonstrate that breadth and read count alone cannot identify the true host or exclude laboratory and environmental sources.

## Interpretation and stopping decision

The expanded search establishes that HuCSFDV1-like and other focal densovirus sequences recur in diverse SRA datasets and that some signals are genome-wide, reproducible, and sequence-divergent from their nominated references. It does not establish productive infection, replication, transmission, or disease causation in humans or other mammals. Biological claims require project controls, independent molecules after deduplication, distributed genome breadth, sample-specific variation, coherent batch behavior, and—where relevant—molecular-age evidence.

The experiment is complete for its discovery, remapping, ancient-DNA, project-wide viral-screening, and bounded strong-signal objectives. The seven time-limited follow-up runs are preserved as unresolved outcomes; rerunning them is optional and is not required to support the present conclusions.

## Reproducibility and retained evidence

- [Main experiment record](32783.md)
- [Analysis index](analyses/README.md)
- [Strong-signal follow-up](analyses/strong-densovirus-follow-up/README.md)
- [Compact results index](results/README.md)
- [Verification record](VERIFICATION.md)
- [Archival record](ARCHIVE.md)
- [Decision ledger](DECISIONS.md)

The checksum-frozen Logan SAM supplied by Rayan, scripts, frozen manifests, reference identities, software versions, compact result tables, and mapped-only BAM/BAI evidence are retained in the experiment's LabKey `@files` area. Raw SRA and FASTQ files are not retained because they remain recoverable from their public accessions.
