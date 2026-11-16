# RNA-MHscan
An RNA-based Pipeline for Detecting Microhomology at _BCR::ABL1_ Genomic Breakpoints from
total-RNA hybridization-capture sequencing

## Overview
Given STAR alignments (main + chimeric) and curated BCR and ABL1 breakpoint
coordinates, MHChaser:

1. checks alignment-file integrity (`samtools quickcheck`, index, optional full decode);
2. extracts soft-clipped reads spanning the breakpoints from the chimeric and main
   alignments, with all their mates and split segments, and keeps reads whose longest
   soft-clip is ≥10 bp and that are not spliced;
3. re-aligns them with BWA-MEM, so each split read has a primary and a supplementary
   alignment that each extend only as far as their own reference;
4. builds BCR-side and ABL1-side consensus sequences and reports the longest overlap
   between them as the microhomology, with the number of supporting reads;
5. cross-checks each candidate against the soft-clipped sequence to remove
   tandem-duplication artifacts;
6. writes one result table, plus IGV batch files and optional snapshots.

