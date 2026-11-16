"""Step 4b - breakpoint window filter and sequence extraction.

Window filter: a read is kept if either edge of [bp - bp_window, bp + bp_window]
lies within [POS, POS + read_length], POS being the 1-based alignment start.
Aligned sequence: bases under CIGAR M only (soft-clips and insertions skipped).
Soft-clip sequence: leading clip for ABL1-side reads, trailing clip for BCR-side reads.
"""

from __future__ import annotations

import re
from typing import List, Optional, Tuple

import pysam

MATCH, INS, DEL, REFSKIP, SOFT, HARD = 0, 1, 2, 3, 4, 5

_LEAD_S = re.compile(r"^(\d+)S")
_TRAIL_S = re.compile(r"(\d+)S$")


def in_breakpoint_window(pos1: int, breakpoint: int, window: int, read_length: int) -> bool:
    read_end = pos1 + read_length
    lo, hi = breakpoint - window, breakpoint + window
    return (pos1 <= lo <= read_end) or (pos1 <= hi <= read_end)


def matched_sequence(read: pysam.AlignedSegment) -> str:
    seq, cig = read.query_sequence, read.cigartuples
    if seq is None or cig is None:
        return ""
    pos, out = 0, []
    for op, length in cig:
        if op == MATCH:
            out.append(seq[pos:pos + length])
            pos += length
        elif op in (INS, SOFT):
            pos += length
    return "".join(out)


def softclip_sequence(read: pysam.AlignedSegment, side: str) -> Optional[str]:
    seq, cigar = read.query_sequence, read.cigarstring
    if not seq or not cigar:
        return None
    if side == "abl":
        m = _LEAD_S.match(cigar)
        return seq[: int(m.group(1))] if m else None
    m = _TRAIL_S.search(cigar)
    return seq[-int(m.group(1)):] if m else None


def extract_side(reads: List[pysam.AlignedSegment], side: str, breakpoint: int,
                 window: int, read_length: int
                 ) -> Tuple[List[Tuple[str, str]], List[Tuple[str, str, str]]]:
    """Return (matched [(name, seq)], softclip [(name, cigar, seq)]) for one side."""
    matched, clipped = [], []
    for r in reads:
        if not in_breakpoint_window(r.reference_start + 1, breakpoint, window, read_length):
            continue
        if not r.is_unmapped:
            m = matched_sequence(r)
            if m:
                matched.append((r.query_name, m))
        sc = softclip_sequence(r, side)
        if sc is not None:
            clipped.append((r.query_name, r.cigarstring, sc))
    return matched, clipped


def write_table(rows, path) -> None:
    with open(path, "w") as fh:
        for row in rows:
            fh.write("\t".join(row) + "\n")
