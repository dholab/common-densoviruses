# Compact results index

This directory contains text tables and small reports suitable for Git and long-term review. Large evidence packages are stored in staging and mirrored to LabKey WebDAV; their locations and checksums are documented in the corresponding analysis records.

| Result | Purpose |
|---|---|
| [Expanded SRA metadata](sra-densovirus-metadata.md) | Human-readable summary of the 1,151 Logan-qualified runs |
| [Mapped-read counts](logan-mapped-read-counts.tsv) | Full-read minimap2 counts for every qualified run |
| [Densovirus reconciliation](reconciliation.tsv) | Validation state for all staged mapped-only BAM results |
| [`ERR13760299` authenticity](ERR13760299-authenticity/report.md) | Coverage and terminal-damage report |
| [`ERR13760302` authenticity](ERR13760302-authenticity/report.md) | Lower-depth comparison report |
| [Between-sample consensus comparison](ERR13760299-vs-ERR13760302-consensus/report.md) | Callable sites and provisional differences |
| [Focused EsViritu results](esviritu/README.md) | Two-sample four-pass screen |
| [Project-wide EsViritu tables](esviritu-project/README.md) | Complete 768-run density and compact damage tables |
| [Core-nt checkpoint tables](kraken-core-nt-project/README.md) | Validated checkpoint reconciliation and compact taxonomy summaries |
| [Strong-densovirus follow-up tables](strong-densovirus-follow-up/provisional-report.md) | Competitive-remapping reconciliation, BioSample/project summaries, controls, and conservative evidence labels for the 125-run panel |

Tabular files use UTF-8 text with a header row and tab delimiters unless their suffix indicates JSON or Markdown. Counts must be interpreted with the method-specific caveats in the linked analysis documents.
