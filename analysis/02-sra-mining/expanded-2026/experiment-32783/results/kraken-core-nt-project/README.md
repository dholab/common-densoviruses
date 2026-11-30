# Kraken2/core-nt compact results

These Git-safe tables describe the validated bounded 48-run production checkpoint plus the independent `ERR13760299` positive smoke. See the [analysis record](../../analyses/kraken-core-nt-project/README.md) before interpreting taxonomic labels.

| File | Meaning |
|---|---|
| `reconciliation.tsv` | All 768 frozen production assignments; raw transaction state plus `checkpoint_disposition` distinguishes 48 included runs from 720 `not_run_by_design` rows |
| `run-summary.tsv` | Input, classified, human-clade, and viral-clade counts/fractions for 48 production packages plus the positive smoke |
| `viral-summary.tsv` | Every taxon row descending from the core-nt viral root for those 49 packages |

The all-taxa table is useful for audit but is too large and too easy to overinterpret for Git. It and the original per-read Kraken/Bracken evidence packages are retained in LabKey with streamed SHA-256 verification.

Regenerate after independently validating staged packages:

```bash
PYTHONPATH=src python scripts/reconcile_kraken_core_nt_campaign.py
PYTHONPATH=src python scripts/summarize_kraken_core_nt.py \
  --source production=/staging/groups/oconnor_group/32783/kraken-core-nt/production/kraken-2.1.5-577463de/results \
  --source smoke=/staging/groups/oconnor_group/32783/kraken-core-nt/smoke/kraken-2.1.5-577463de-results \
  --run-output results/kraken-core-nt-project/run-summary.tsv \
  --taxon-output /staging/groups/oconnor_group/32783/archive/kraken-core-nt/all-taxa-summary.tsv \
  --viral-output results/kraken-core-nt-project/viral-summary.tsv
```

The smoke accession duplicates neither a production result nor an assignment in the 48-run checkpoint. If a future checkpoint includes it, the named-source summarizer will reject the duplicate instead of silently double-counting it.
