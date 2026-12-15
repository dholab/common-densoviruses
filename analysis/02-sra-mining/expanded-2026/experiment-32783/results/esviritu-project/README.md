# Project-wide EsViritu result tables

These Git-safe tables summarize the completed dual-pass EsViritu 1.3.4 screen of all 768 `PRJEB76548` runs. They contain no BAM, SRA, FASTQ, SIF, or other large binary objects.

- `entry-status.tsv`: all 1,536 run/pass entries. There are 1,534 `complete` entries and two valid `no_hits` entries, both for `ERR13759787`; no entry is pending or failed.
- `virus-density.tsv`: 7,296 per-run/pass/reference rows. Distinct normalized templates per million original spots are the primary comparison; read-assignment densities and EsViritu RPKMF are secondary measures.
- `damage-canonical-by-run.tsv`: coordinate-deduplicated host-filtered canonical 5′ C→T plus 3′ G→A counts at position 1 and background positions 2–5 for each run/reference pair with an opportunity.
- `damage-canonical-by-virus.tsv`: the same damage counts aggregated by reference accession, including one-sided Fisher exact tests.

The complete 271-MB substitution table is intentionally excluded from Git. It remains part of the LabKey/staging archive because it contains every end, position, reference base, read base, screen, and run. The compact tables above retain the evidence used for the documented terminal-damage comparisons.

Regeneration:

```bash
pixi run python scripts/summarize_esviritu_project.py --output-dir /path/to/full-output
pixi run python scripts/summarize_esviritu_damage_compact.py \
  --damage /path/to/full-output/damage-summary.tsv \
  --density /path/to/full-output/virus-density.tsv \
  --by-run results/esviritu-project/damage-canonical-by-run.tsv \
  --by-virus results/esviritu-project/damage-canonical-by-virus.tsv
```

The LGE-transferable archives and their checksum/status sidecars remain under `/staging/groups/oconnor_group/32783/esviritu/project/results` and are named `<run>.<pass>.esviritu-lge.tar.gz`.
