# Method

This page describes exactly what each step computes. Defaults are given in brackets.

## 1. Integrity check

Every alignment file is tested with `samtools quickcheck` (truncation, missing EOF
block, corrupt header); index presence is reported, and `--deep-qc` decodes every
record. A sample whose chimeric file fails is skipped; if only the main file fails,
the sample is analysed from the chimeric file alone.

## 2. Candidate junction reads

The chimeric and main STAR alignments are processed independently.

1. Reads overlapping the BCR and ABL1 breakpoints ± `extract_window` [5 bp] are fetched.
2. A read is a candidate if its CIGAR contains a soft-clip, it lies on the BCR or ABL1
   chromosome, and its mate lies on
   - the other fusion chromosome (chimeric file), or
   - either fusion chromosome, including the same one (main file).
3. All records of the candidate read names (mates, supplementary segments) are taken
   from the file in which they were found. The two sets are merged and sorted.
4. Records are kept if their longest single soft-clip is ≥ `min_softclip` [10 bp] and
   the CIGAR contains no reference skip (N). This removes short terminal clips
   (sequencing error, adapter remnants) and spliced alignments.

## 3. Re-alignment

STAR chimeric alignments can place the junction ambiguously where *BCR* and *ABL1* share
similar sequence, assigning part of an ABL1-derived read to *BCR* (or the reverse) and
producing apparent mismatches and false microhomology. Candidate reads are therefore
re-aligned with BWA-MEM before microhomology is assessed.

Kept records are converted to FASTQ (`samtools fastq`; secondary and supplementary
records excluded, so each read is aligned once) and aligned with BWA-MEM
[`-Y -T 0 -B 6 -O 5 -E 2 -L 2,2 -K 15`]:

- `-Y` soft-clips supplementary alignments, so every record keeps the full read sequence;
- `-T 0` reports alignments regardless of score;
- `-B 6 -O 5 -E 2` mismatch, gap-open and gap-extension penalties;
- `-L 2,2` low clipping penalty, so alignments are clipped at the junction instead of
  being extended across it with mismatches;
- `-K 15` fixed batch size, so results do not depend on the thread count.

Only soft-clipped records are kept.

## 4. Junction reads and sequences

**Classification.** Secondary alignments are skipped. A record is a BCR-side junction
read if it is on the BCR chromosome, its SA tag lists the ABL1 chromosome, and its
CIGAR starts with M and contains a later soft-clip (M→S). It is an ABL1-side read if
it is on the ABL1 chromosome, its SA tag lists the BCR chromosome, and its CIGAR starts
with a soft-clip (S→M). Insertions are ignored when reading the CIGAR. The SA tag is
parsed by chromosome name.

**Window filter.** A read is kept if either edge of [breakpoint − `bp_window`,
breakpoint + `bp_window`] [30 bp] lies within [POS, POS + `read_length`] [146 bp],
POS being the 1-based alignment start.

**Sequences.** The aligned sequence of each read is the bases under CIGAR M
(soft-clips and insertions excluded). The soft-clipped sequence is the trailing clip
of BCR-side reads and the leading clip of ABL1-side reads.

## 5. Consensus and microhomology

For each side, aligned sequences are bucketed by the `anchor_nt` [5] bases nearest the
breakpoint (last bases for BCR, first bases for ABL1). Within a bucket, a sequence
joins the first cluster holding a member that contains it, is contained in it, or
shares a suffix–prefix overlap of ≥ `min_overlap` [10] nt. Clusters are ranked by size
(ties keep their order of appearance). The largest cluster's sequences are aligned at
the breakpoint end (right-aligned for BCR, left-aligned for ABL1) and a consensus is
called by majority base. Its cluster size is the side's supporting read count.

Microhomology is the longest suffix of the BCR consensus that equals a prefix of the
ABL1 consensus. Because each consensus contains only bases aligned to its own
reference, these bases align to both and cannot be assigned to either partner alone.
The adjacent-repeat flags record whether the BCR consensus ends, or the ABL1 consensus
begins, with two tandem copies of the motif.

## 6. Soft-clip cross-validation

For each side, the most frequent aligned sequence and the most frequent soft-clipped
sequence are compared: BCR, end of aligned vs start of soft-clip; ABL1, end of
soft-clip vs start of aligned. These two sequences sit next to each other within the
same read, so an overlap between them is a tandem copy inside the read. If both sides
return the same overlap and it equals the microhomology, the fusion keeps two adjacent
copies of the motif, one from *BCR* and one from *ABL1* (`tandem_dup_flag = yes`). MMEJ
repair is expected to retain a single copy, so these junctions are excluded from the ≥2
and ≥3 bp calls and classified MMEJ⁻.

## 7. Classification

`MMEJ+` if microhomology ≥ `mmej_min` [3 bp] with a single copy at the junction;
`no_call` if either side has no supporting reads; otherwise `MMEJ-` (including junctions
with two adjacent copies of the motif).
