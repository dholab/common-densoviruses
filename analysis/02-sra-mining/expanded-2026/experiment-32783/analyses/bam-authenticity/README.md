# BAM-native ancient-DNA authenticity analyses

## Question and inputs

Do densovirus-mapped molecules in the two priority ancient-DNA libraries have terminal substitutions consistent with post-mortem damage? The inputs are the retained mapped-only BAMs for `ERR13760299` and `ERR13760302`; their exact BAM identities and count checks are recorded in [VERIFICATION.md](../../VERIFICATION.md) and the linked reports.

## Method

These analyses test whether densovirus-mapped molecules have orientation-correct terminal substitution patterns expected from ancient DNA. They use primary alignments with MAPQ at least 20 and exclude clipped physical termini from the corresponding end-damage calculation.

## Results

- [`ERR13760299`](../../results/ERR13760299-authenticity/report.md): strong first-position damage peaks—5-prime C-to-T 2.59% and 3-prime G-to-A 4.46%, respectively 5.7- and 6.2-fold above pooled positions 2–10—on genome-wide, high-depth signal.
- [`ERR13760302`](../../results/ERR13760302-authenticity/report.md): genome-wide but much lower-depth signal, with no observed first-position C-to-T or G-to-A events. The negative result is underpowered and does not establish modern contamination.

## Interpretation and retained outputs

Ancient-like damage supports the age of molecules, not infection of the ancient individual. Ancient environmental DNA, cross-library transfer of already-damaged molecules, and capture-related artifacts remain alternatives without appropriate project controls.

The two linked reports contain the complete thresholds, opportunity counts, substitutions, statistical comparisons, and machine-readable output links. The source BAMs are retained outside Git in staging and the LabKey archive.
