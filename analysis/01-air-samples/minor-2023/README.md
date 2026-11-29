# Minor et al. (2023) air metagenomes

The supplement reports target-level results from the November 25, 2026 EsViritu batch for [PRJNA950127](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA950127). The [2023 paper](https://doi.org/10.1038/s41598-023-48352-6) describes the original sampling and sequencing. Densovirus calls here come from retrospective analysis.

## Counting runs and interpreting the metrics

The SRA library names identify three no-template controls. The 23 air runs represent 22 BioSamples because SRR24010786 and SRR24010787 share SAMN33976212. EsViritu reported a HuCSFDV1 match in 18 air runs representing 17 BioSamples. It also reported eight reads in control NTC_28210 (SRR24010794), so background or carryover remains a possible explanation for some detections. Counts are across the published runs under this BioProject and do not estimate prevalence.

The run table uses NA when EsViritu returned no target row. It reports read count, covered bases and consensus-to-reference identity for NC_076998.1. Reference breadth is covered bases divided by 4,678. Identity is EsViritu's reported consensus-reference statistic, not a pairwise comparison with the school datasets. SRR24010792 is the air run with the highest reported read count and breadth. Window means describe depth, while the reported covered-base count describes breadth. A positive mean in a window does not imply that every base in that window is covered. The IGV.js panel uses a coordinate-only scaffold to display those same window means.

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

[Coverage plot](../../../docs/07-minor-air/coverage.svg) · [Run table](../../../docs/07-minor-air/data/runs.tsv) · [Interactive viewer](https://dholab.github.io/common-densoviruses/07-minor-air/)
