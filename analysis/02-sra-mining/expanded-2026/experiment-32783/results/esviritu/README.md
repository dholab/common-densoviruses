# Compact EsViritu results

This directory contains only small, versionable outputs from the two-sample dual-pass screen.

- `four-pass-summary.tsv` normalizes every reported assembly across two samples and two passes.
- `candidate-validation.tsv` compares sensitivity and host-filtered evidence by sample and assembly.
- `status/` contains the final worker status records.
- `raw/<run>/<pass>/` contains the versioned EsViritu TSVs, consensus FASTAs, parameter/read-stat YAML, fastp JSON, and concise EsViritu logs.

Regenerate the normalized tables with:

```bash
pixi run python scripts/summarize_esviritu.py
```

The large input reads and intermediate BAM/FASTQ files were deleted from execute scratch. Exact fastp HTML and verbose console logs are intentionally left out of Git because they are bulky/noisy generated reports; they remain in the checksum-validated staging archives under `/staging/groups/oconnor_group/32783/esviritu/results`.
