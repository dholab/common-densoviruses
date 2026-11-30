# Project-wide EsViritu screen

## Question and scope

This analysis asks which viral references recruit reads in the ancient-DNA project `PRJEB76548`, whether `ERR13760299` and `ERR13760302` are unusual within that project, and whether mapped fragments have terminal substitutions consistent with ancient DNA. All 768 runs (732 BioSamples) were screened twice: a sensitivity pass and a human/PhiX-filtered pass.

These are 1240K human-targeted capture libraries, not unbiased metagenomes. Detection density is useful for within-project comparison, but it is not viral load, infection prevalence, or an unbiased description of sample composition.

## Method and completion

EsViritu 1.3.4 used the v3.2.4 virus-pathogen reference. Each run/pass retained its final mapped BAM/index, compact tables, provenance, and checksums in an LGE-transferable tar archive. SRA and FASTQ inputs and unretained intermediate BAMs were removed from execute-node scratch.

The final reconciliation validates all 1,536 expected entries: 1,534 contain completed result packages and both passes of `ERR13759787` are legitimate no-hit entries. No entry is pending, failed, or represented by a missing file.

## Main findings

The host-filtered pass identifies the following prominent signals after collapsing display-name annotations. Counts are distinct normalized templates, not raw read assignments.

| Signal | Positive runs | Total templates | Largest run |
|---|---:|---:|---|
| Sewage-associated gemycircularvirus 1 | 387 | 81,377 | `ERR13760084` (13,621) |
| Human CSF-associated densovirus | 3 | 35,692 | `ERR13760299` (35,403) |
| High Island virus | 595 | 18,575 | `ERR13760180` (662) |
| Sewage-derived gemycircularvirus 1 | 68 | 1,609 | `ERR13759747` (168) |
| Avian paramyxovirus 1 | 255 | 1,255 | `ERR13760258` (62) |
| Hepatitis B virus | 44 | 140 | `ERR13759713` (12) |
| Human herpesvirus 6B | 2 | 32 | `ERR13759538` (29) |
| Human herpesvirus 6A | 2 | 27 | `ERR13759567` (25) |
| Human parvovirus B19 | 4 | 12 | `ERR13759776` (6) |

`ERR13760299` is the decisive densovirus outlier: 35,403 distinct templates, compared with 287 in `ERR13760302` and two in `ERR13760301`. Direct minimap2 mapping and core-nt independently corroborate this signal. The much smaller `ERR13760302` signal remains real but supplies too little terminal-damage opportunity for a useful authenticity test.

Many other labels recur across hundreds of libraries. Their project-wide recurrence, capture-enriched input, and—in some cases—many assignments but few or no distinct templates make systematic cross-mapping, capture cross-reactivity, or shared environmental/library material more plausible than hundreds of independent infections. Calls appearing only in the sensitivity pass, including widespread coronavirus, Ngari-virus, measles, and mammarenavirus labels, are especially vulnerable to human-read cross-mapping.

## Terminal damage

For host-filtered, coordinate-deduplicated records, the canonical first-position signal combines 5′ C→T and 3′ G→A and compares it with positions 2–5.

| Signal | Position-1 changes/opportunities | Positions 2–5 | Enrichment | Interpretation |
|---|---:|---:|---:|---|
| Human CSF-associated densovirus | 68/1,959 (3.47%) | 40/7,812 (0.51%) | 6.78× | Strong ancient-like terminal enrichment; driven by `ERR13760299` |
| High Island virus | 118/1,312 (8.99%) | 97/4,132 (2.35%) | 3.83× | Ancient-like molecules, but widespread assignment argues against interpreting this as infection |
| Sewage-associated gemycircularvirus 1 | 315/5,983 (5.26%) | 456/23,379 (1.95%) | 2.70× | Ancient-like molecules with the same assignment/source caveat |
| Hepatitis B virus, collapsed across references | 5/30 (16.67%) | 2/141 (1.42%) | 11.75× | Interesting aggregate candidate, but sparse and not proof for any individual |
| Human herpesvirus 6A | 2/8 (25%) | 0/22 | — | Too sparse; chromosomally integrated HHV-6/host sequence is an alternative |
| Human parvovirus B19 | 1/4 (25%) | 0/8 | — | Too sparse for an authenticity conclusion |

For `ERR13760299` specifically, densovirus has 68/1,925 position-1 changes versus 40/7,600 at positions 2–5 (6.71×; one-sided Fisher `p=2.74×10⁻²²`). `ERR13760302` has 0/34 versus 0/209: an underpowered result, not affirmative evidence of modern contamination.

Terminal deamination supports ancient-like source molecules and argues against a purely modern contaminant, but it does not authenticate the taxonomic assignment. Ancient human, environmental, or other captured fragments can still cross-map to viral references. Credible infection candidates require competitive direct remapping, distributed genome breadth, independent molecules after deduplication, sequence/consensus review, and coherent batch and archaeological context.

## Outputs

- [Entry reconciliation](../../results/esviritu-project/entry-status.tsv)
- [Virus-density table](../../results/esviritu-project/virus-density.tsv)
- [Canonical damage by run](../../results/esviritu-project/damage-canonical-by-run.tsv)
- [Canonical damage by accession](../../results/esviritu-project/damage-canonical-by-virus.tsv)
- Full BAM-containing LGE archives: `/staging/groups/oconnor_group/32783/esviritu/project/results`

Native LGE import/build/open testing remains a downstream interoperability check. The archives are checksum-validated and retain the intended evidence, but that is distinct from demonstrating successful import into a particular future LGE release.
