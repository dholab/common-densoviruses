# 07 — Densovirus screen of ZEPHYR human nasal swab metagenomes

Contributed by Alessandro Zulli (SecureBio), in response to the question raised by Marc
Johnson and Dave O'Connor of whether densoviruses appear in nasal swab metagenomic data.

**Summary: a whole-read alignment screen of 434,449,116 ONT reads (389.4 Gbp) from 260
pooled human nasal swab libraries recovered three verified parvovirus reads in two
non-control samples. Two are divergent Densovirinae (~82% identity to a bird-associated
ambidensovirus); one is a near-exact match (99.4%) to an unclassified, beetle-associated
Parvoviridae record. None of the three are HuCSFDV1-like.**

Full pipeline, source code, and intermediate outputs:
<https://github.com/securebio/densovirus-zephyr> (private; access on request to
Alessandro Zulli, <alessandro@securebio.org>).

## Samples

ZEPHYR is SecureBio's nasal swab metagenomic sequencing program. Swabs are pooled into
libraries and sequenced on Oxford Nanopore. Relevant to interpretation here, the ZEPHYR
library preparation includes a **DNA depletion step**, so a single-stranded DNA virus is
expected to be substantially underrepresented relative to an untreated metagenome.

The screen covered the 260 libraries whose raw FASTQs were in S3 Standard storage as of
2026-11-12 (17 deliveries, 2026-08-14 – 2026-11-06 by delivery date; 2026-07-30 –
2026-11-05 by collection date for the 188 libraries joined to collection metadata). All
earlier ZEPHYR raw reads — 27,921 files, 1.68 TB — are in Deep Archive and were not
screened. Sites are in the Boston and Miami metropolitan areas and are pseudonymized here
as `zephyr-site-A` and `zephyr-site-B`; the underlying sample metadata is held by SecureBio
and is not redistributed in this repository.

## Methods

Three steps, all in the `densovirus-zephyr` repository above.

1. **Reference construction** (`build_ref.py`). Every non-Parvovirinae Parvoviridae
   sequence in NCBI nuccore between 300 and 20,000 bp was downloaded as a target set
   (3,537 sequences), together with ~140 Parvovirinae RefSeq genomes as decoys so that
   vertebrate parvovirus reads would not be forced onto the nearest densovirus. Because
   ICTV split the former subfamily Densovirinae across five invertebrate subfamilies of
   Parvoviridae (Densovirinae, Hamavirinae, Penbrevirinae, Hepanvirinae, Metallovirinae),
   "densovirus" here means Parvoviridae outside Parvovirinae. Parvoviridae records that
   NCBI has not assigned to a subfamily are reported separately as *unplaced
   parvoviridae*. HuCSFDV1 was included as a target
   ([NC_076998.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_076998.1) and
   [KX035107.1](https://www.ncbi.nlm.nih.gov/nuccore/KX035107.1)).

2. **Permissive scan** (`scan.py`). Each raw FASTQ was streamed from S3 and mapped with
   `minimap2 -x map-ont --sam-hit-only` against the reference. This screen deliberately
   over-calls: several NCBI parvovirus records carry human Alu elements or long AT runs,
   which recruit human and low-complexity reads at ~50–110 aligned bases.

3. **Competitive verification** (`summarize.py`). Reads whose primary scan alignment had
   ≥150 aligned bases (8,426 reads) were cut to their aligned window ±1 kb and re-mapped
   simultaneously against three references: the Parvoviridae target set, an all-virus
   index, and a human index (the latter two from SecureBio's mgs-workflow reference index,
   build 2026-10-02). A read was kept only when its best parvovirus alignment
   had **≥150 matching bases, ≥65% identity, ≥4.5 3-mer Shannon entropy in the aligned
   segment, and a higher alignment score than any competing human or non-Parvoviridae
   virus alignment**. Three reads survived.

   The entropy filter did most of the work: of the 8,426 candidates, all but 3 were
   low-complexity repeats landing on AT-rich stretches of metagenome-derived parvovirus
   records (3-mer entropy ~3.0, against 5.5+ for the three surviving reads).

   Windowing is a speed measure — ZEPHYR ONT reads run up to 1.5 Mb, and mapping them
   whole against an all-virus database is prohibitively expensive without improving the
   result.

## Results

Counts, identities, and the per-taxon table are in
[`metadata/zephyr-screen-summary.md`](metadata/zephyr-screen-summary.md). Sequences are in
[`sequences/zephyr-verified-reads.fasta`](sequences/zephyr-verified-reads.fasta).

Three verified reads in two libraries, both non-control:

- **zephyr-site-A (Miami metro area, collected 2026-10-13) — two reads, Densovirinae.**
  Two independent reads hitting the same region of a coherent cluster of bird-associated
  densovirus genomes (*Accipiter gentilis ambidensovirus*
  [MW046524.1](https://www.ncbi.nlm.nih.gov/nuccore/MW046524.1), *Phoenicurus auroreus
  ambidensovirus*, and two *Ambidensovirus* sp. MAGs) at ~82% nucleotide identity over
  228–242 matching bases. That is too divergent to assign to a named species. The pattern —
  two independent reads, same region, consistent divergence from a coherent reference
  cluster — is what a genuine, divergent, low-abundance densovirus would look like. One of
  the two reads also aligns 664 bp to
  [PP793410.1](https://www.ncbi.nlm.nih.gov/nuccore/PP793410.1) at ~72%.

- **zephyr-site-B (Boston metro area, collected 2026-10-16) — one read, unplaced
  Parvoviridae.** mapq 60 at 99.4% identity over 503 bases to
  [BK066883.1](https://www.ncbi.nlm.nih.gov/nuccore/BK066883.1) (*Parvovirus
  cryptolestes6245s2*, a beetle-associated record NCBI has not placed in a subfamily), so
  the match itself is not in question. The read carries the same reference region twice in
  overlapping tandem (ref 2428–2934 and 2573–2957). That is either a rolling-circle
  replication intermediate — parvoviruses replicate by rolling-hairpin — or an
  amplification chimera. We cannot presently distinguish these.

None of the three reads hit anything in the human index, the all-virus database, or a
17 GB contaminant-genome index, so no non-viral source accounts for them.

**No HuCSFDV1.** HuCSFDV1 was a target in the reference set, and no read passed the
verification filter against either HuCSFDV1 record. Against 434 million nasal swab reads
this is a meaningful negative, though see the limitations below on how hard DNA depletion
and archive coverage make it to put a bound on it.

For context, SecureBio's standard Kraken-based mgs-workflow reports for these same
deliveries contain no Parvoviridae calls at any rank. This alignment screen is the only
evidence either way for these samples.

## Limitations

- **Three reads.** Of order one verified read per 10⁸. There is no coverage, no contig, and
  no consensus genome; each call rests on a single alignment.
- **DNA depletion.** ZEPHYR library prep depletes DNA, so a ssDNA virus is expected to be
  substantially underrepresented. Absence of a stronger signal cannot be read as absence of
  the virus, and the detection rate here should not be compared directly against
  non-depleted protocols such as air or plasma metagenomes.
- **Partial archive.** Only the 260 libraries in S3 Standard were screened; 27,921 earlier
  ZEPHYR files (1.68 TB) remain in Deep Archive and were never searched. The screened
  window is roughly three months.
- **The Boston read is equally consistent with invertebrate material.** A 99.4% match to a
  beetle-associated Parvoviridae record in a nasal swab is at least as easily explained by
  environmental or dietary invertebrate material as by infection. It should not be read as
  evidence of human tropism.
- **The Miami reads cannot be named.** At ~82% identity the nearest named relatives are
  bird-associated ambidensoviruses, which is suggestive but not an assignment.
- **Reference ambiguity.** Subfamily calls follow NCBI's current assignments. One of the
  three reads falls in a record NCBI has not placed in any subfamily, so its "densovirus"
  status depends on where that record eventually lands.
- **Index hopping was not specifically assessed.** The 7 negative control libraries in the
  screened set carried zero verified reads, which is reassuring, but no dedicated
  index-hopping analysis was run.
- **Metadata coverage.** 72 of the 260 libraries did not join to collection metadata. Both
  positive libraries did join, and both are non-control.
- **The candidate table is not in this repository.** The 8,426-read candidate table lives in
  the analysis work directory, not in version control, so the counts upstream of the three
  verified reads are reported here rather than recomputable from these files.

## Open questions

1. Are the two Miami reads worth chasing with a targeted deep screen of the Deep Archive
   libraries from that site? Restoring the archive is cheap (~$14 Bulk, ≤48 h) if the
   signal is worth it.
2. Would you like the sub-threshold candidate reads that aligned to HuCSFDV1 but failed
   verification, if any exist? That table is in the work directory and has not yet been
   inspected specifically for HuCSFDV1.
3. Does the overlapping tandem duplication in the Boston read look like a replication
   intermediate to you, or like an amplification artifact?
4. Is a nasal swab a sample type where you would expect HuCSFDV1, given that your air
   signal may be skin-derived?
