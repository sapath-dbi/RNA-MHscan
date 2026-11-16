"""Step 4a - junction read classification.

BCR-side read : aligned to the BCR chromosome, SA partner on the ABL1 chromosome,
                CIGAR starts with M and has a soft-clip after it (M -> S).
ABL1-side read: aligned to the ABL1 chromosome, SA partner on the BCR chromosome,
                CIGAR starts with a soft-clip (S -> M).
Secondary alignments are skipped; insertions are ignored when reading CIGAR structure.
The SA tag is parsed by chromosome name, so a position or mapQ value such as
'...,29,' is never mistaken for chromosome 9.
"""

from __future__ import annotations

from typing import List, Tuple

import pysam

MATCH, INS, SOFT = 0, 1, 4


def classify(read: pysam.AlignedSegment, side: str) -> bool:
    if read.cigartuples is None:
        return False
    ops = [op for op, _ in read.cigartuples]
    if SOFT not in ops or MATCH not in ops:
        return False
    compact = [op for op in ops if op != INS]
    if side == "bcr":
        return compact[0] == MATCH and SOFT in compact
    if side == "abl":
        return compact[0] == SOFT
    raise ValueError("side must be 'bcr' or 'abl'")


def sa_chromosomes(read: pysam.AlignedSegment) -> List[str]:
    if not read.has_tag("SA"):
        return []
    return [entry.split(",")[0] for entry in read.get_tag("SA").split(";") if entry]


def split_junction_reads(bam_path, chrom_bcr: str, chrom_abl1: str
                         ) -> Tuple[List[pysam.AlignedSegment], List[pysam.AlignedSegment]]:
    """Return (bcr_side_reads, abl_side_reads) from a re-aligned BAM, in file order."""
    bcr, abl = [], []
    with pysam.AlignmentFile(str(bam_path), "rb") as fh:
        for r in fh.fetch(until_eof=True):
            if r.is_secondary or r.is_unmapped or not r.has_tag("SA"):
                continue
            partners = sa_chromosomes(r)
            ref = str(r.reference_name)
            if ref == chrom_bcr and chrom_abl1 in partners and classify(r, "bcr"):
                bcr.append(r)
            elif ref == chrom_abl1 and chrom_bcr in partners and classify(r, "abl"):
                abl.append(r)
    return bcr, abl


def write_reads(reads, template_path, out_path) -> None:
    with pysam.AlignmentFile(str(template_path), "rb") as tmpl, \
            pysam.AlignmentFile(str(out_path), "wb", template=tmpl) as out:
        for r in reads:
            out.write(r)
