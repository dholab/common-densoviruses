# ZEPHYR nasal swab densovirus screen — summary

Alignment screen of pooled human nasal swab metagenomes (ZEPHYR, SecureBio) against a
Parvoviridae reference set. Site identifiers are pseudonymized; the underlying sample
metadata is held by SecureBio and is not redistributed here.

## Screen scope

| Quantity | Value |
|---|---:|
| Libraries scanned | 260 |
| Reads scanned | 434,449,116 |
| Bases scanned | 389,436,391,976 (389.4 Gbp) |
| Sequencing platform | Oxford Nanopore (ONT) |
| Sample type | Human nasal swabs, pooled per library |
| Collection dates (libraries with metadata) | 2026-07-30 – 2026-11-05 |
| Libraries with joined collection metadata | 188 of 260 |
| Negative control libraries | 7 (0 verified reads) |
| Candidate reads (≥150 aligned bases) | 8,426 |
| Verified parvovirus reads | 3 |

## Verified reads

| Read | Site | Collected | Best hit | Taxon | Subfamily | Matching bases | Identity |
|---|---|---|---|---|---:|---:|---:|
| `zephyr-site-A-read-1` | zephyr-site-A (Miami metro area) | 2026-10-13 | [MW046524.1](https://www.ncbi.nlm.nih.gov/nuccore/MW046524.1) | *Accipiter gentilis ambidensovirus* | Densovirinae | 242 | 0.820 |
| `zephyr-site-A-read-2` | zephyr-site-A (Miami metro area) | 2026-10-13 | [MW046524.1](https://www.ncbi.nlm.nih.gov/nuccore/MW046524.1) | *Accipiter gentilis ambidensovirus* | Densovirinae | 228 | 0.823 |
| `zephyr-site-B-read-1` | zephyr-site-B (Boston metro area) | 2026-10-16 | [BK066883.1](https://www.ncbi.nlm.nih.gov/nuccore/BK066883.1) | *Parvovirus cryptolestes6245s2* | unassigned | 503 | 0.994 |

Both source libraries are non-control samples. Sequences are in
[`../sequences/zephyr-verified-reads.fasta`](../sequences/zephyr-verified-reads.fasta);
FASTA headers retain the original ONT read UUIDs so they can be matched to the three
sequences circulated by email on 2026-11-12.

## Per-taxon counts

| Call | Taxon | Reads | Libraries | Median matching bases | Median identity |
|---|---|---:|---:|---:|---:|
| densovirus | *Accipiter gentilis ambidensovirus* | 2 | 1 | 235.0 | 0.8215 |
| unplaced parvoviridae | *Parvovirus cryptolestes6245s2* | 1 | 1 | 503.0 | 0.994 |
| vertebrate parvovirus | — | 0 | 0 | — | — |

## HuCSFDV1

HuCSFDV1 was present in the reference set as a target in two records,
[NC_076998.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_076998.1) and
[KX035107.1](https://www.ncbi.nlm.nih.gov/nuccore/KX035107.1). No read passed the
verification filter against either record.
