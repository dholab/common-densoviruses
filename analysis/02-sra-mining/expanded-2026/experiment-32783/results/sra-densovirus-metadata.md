# Expanded densovirus SRA metadata

This report contains **1,151** Logan-selected SRA runs (complete: 1,147, zero_hit: 4).

The canonical complete table is [`sra-densovirus-metadata.tsv`](sra-densovirus-metadata.tsv). It preserves the legacy BioSample, mapped reads, SRA accession, BioProject, submission, organism, SRA sample name, and source name fields and adds NCBI, Logan, remapping, and artifact provenance fields.

For compatibility, the legacy `mapped_reads` field is the number of distinct mapped read templates after remapping; paired `/1` and `/2` records count once.

Before execute-node mapping, remapping metrics are explicitly labeled `pending`; they are not zero-hit calls.

## Highest-priority preview

| SRA accession | BioSample | Organism | Logan references | Logan max aligned bp | Mapping status | Mapped templates |
|---|---|---|---|---:|---|---:|
| SRR25288724 | SAMN36440311 | bat metagenome | densovirus.PQ335166.1 | 282 | complete | 206494 |
| SRR1754483 | SAMN03282914 | Mus musculus | densovirus.NC_076998.1 | 2195 | complete | 160211 |
| SRR22334886 | SAMN31677877 | Dorylus sp. | densovirus.MN687954.1,densovirus.NC_076998.1,densovirus.PQ335166.1 | 786 | complete | 141293 |
| SRR22334884 | SAMN31677879 | Dorylus sp. | densovirus.MN687954.1,densovirus.OQ835745.1 | 667 | complete | 97675 |
| ERR13760299 | SAMEA116120802 | Homo sapiens | densovirus.NC_076998.1 | 2536 | complete | 78663 |
| SRR1754639 | SAMN03282695 | Mus musculus | densovirus.NC_076998.1 | 2653 | complete | 59498 |
| SRR11556555 | SAMN14606515 | Mus musculus | densovirus.NC_076998.1 | 2729 | complete | 53606 |
| SRR22334885 | SAMN31677878 | Dorylus sp. | densovirus.PQ335166.1 | 465 | complete | 40792 |
| SRR24793411 | SAMN35556869 | Mus musculus | densovirus.NC_076998.1 | 259 | complete | 34733 |
| ERR1302947 | SAMEA3887951 | viral metagenome | densovirus.PQ335166.1 | 552 | complete | 33607 |
| ERR1303023 | SAMEA3887951 | viral metagenome | densovirus.PQ335166.1 | 1821 | complete | 32967 |
| SRR12179528 | SAMN15468906 | feces metagenome | densovirus.PQ335166.1 | 1932 | complete | 32227 |
| ERR1301475 | SAMEA3887017 | viral metagenome | densovirus.OQ835745.1 | 369 | complete | 29073 |
| ERR1301564 | SAMEA3887017 | viral metagenome | densovirus.OQ835745.1 | 250 | complete | 28107 |
| SRR31728490 | SAMN45851438 | Stegodyphus dumicola | densovirus.PQ335166.1 | 219 | complete | 26644 |
| SRR27876286 | SAMN39832939 | Mus musculus | densovirus.NC_076998.1 | 575 | complete | 22189 |
| SRR30930627 | SAMN43990825 | Manihot esculenta | densovirus.NC_076998.1 | 1081 | complete | 18175 |
| SRR24010792 | SAMN33976229 | air metagenome | densovirus.NC_076998.1 | 305 | complete | 18119 |
| ERR13366412 | SAMEA115838691 | dust metagenome | densovirus.NC_076998.1 | 1286 | complete | 17888 |
| SRR30615066 | SAMN43557291 | air metagenome | densovirus.PQ335166.1 | 440 | complete | 17677 |
| SRR28572122 | SAMN40763202 | Pholcus phalangioides | densovirus.PQ335166.1 | 4201 | complete | 14846 |
| ERR1301491 | SAMEA3887029 | viral metagenome | densovirus.OQ835745.1 | 934 | complete | 13406 |
| ERR1301580 | SAMEA3887029 | viral metagenome | densovirus.OQ835745.1 | 693 | complete | 13329 |
| ERR16024393 | SAMEA120817492 | gut metagenome | densovirus.NC_076998.1 | 3923 | complete | 12291 |
| ERR13998652 | SAMEA117387603 | feces metagenome | densovirus.PQ335166.1 | 5352 | complete | 12142 |
