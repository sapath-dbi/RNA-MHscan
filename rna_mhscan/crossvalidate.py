"""Step 4d - soft-clip cross-validation of tandem-duplicated motifs.

A candidate microhomology can also arise when a motif is simply present twice
across the junction (BCR ...AGG | AGG... ABL1 -> read ...AGGAGG...). Aligned and
soft-clipped parts of the same read sit next to each other, so an overlap between
them is a tandem copy inside the read, not sequence shared by the two references.

For each side the most frequent aligned and soft-clipped sequences are compared:
  BCR : end of aligned  vs start of soft-clip
  ABL1: end of soft-clip vs start of aligned
If both comparisons return the same sequence and it equals the candidate
microhomology, the junction carries two adjacent copies of the motif and is
flagged (tandem_dup_flag); such junctions are classified MMEJ-.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import List, Tuple

from rna_mhscan.microhomology import longest_overlap


def most_frequent(seqs: List[str]) -> Tuple[int, str]:
    """(count, sequence) of the most frequent exact sequence; ties -> first seen."""
    if not seqs:
        return 0, ""
    seq, n = Counter(seqs).most_common(1)[0]
    return n, seq


@dataclass
class CrossValidation:
    bcr_matched_mode: str = ""
    bcr_softclip_mode: str = ""
    abl_matched_mode: str = ""
    abl_softclip_mode: str = ""
    bcr_shared_seq: str = ""
    abl_shared_seq: str = ""
    shared_seq: str = ""
    tandem_dup_flag: bool = False
    evaluable: bool = False


def cross_validate(bcr_matched: List[str], bcr_softclip: List[str],
                   abl_matched: List[str], abl_softclip: List[str], mh_seq: str) -> CrossValidation:
    cv = CrossValidation()
    _, cv.bcr_matched_mode = most_frequent(bcr_matched)
    _, cv.bcr_softclip_mode = most_frequent(bcr_softclip)
    _, cv.abl_matched_mode = most_frequent(abl_matched)
    _, cv.abl_softclip_mode = most_frequent(abl_softclip)
    cv.evaluable = all([bcr_matched, bcr_softclip, abl_matched, abl_softclip])

    if cv.bcr_matched_mode and cv.bcr_softclip_mode:
        cv.bcr_shared_seq, _ = longest_overlap(cv.bcr_matched_mode, cv.bcr_softclip_mode)
    if cv.abl_softclip_mode and cv.abl_matched_mode:
        cv.abl_shared_seq, _ = longest_overlap(cv.abl_softclip_mode, cv.abl_matched_mode)

    if cv.bcr_shared_seq and cv.bcr_shared_seq == cv.abl_shared_seq:
        cv.shared_seq = cv.bcr_shared_seq
    cv.tandem_dup_flag = bool(cv.shared_seq) and bool(mh_seq) and cv.shared_seq == mh_seq
    return cv
