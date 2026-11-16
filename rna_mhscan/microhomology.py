"""Step 4c - clustering, consensus and microhomology calling.

For each side the aligned sequences are bucketed by the anchor_nt bases nearest
the breakpoint (last bases for BCR, first bases for ABL1); within a bucket a
sequence joins the first cluster holding a member it is contained in / contains,
or overlaps (suffix-prefix) by >= min_overlap nt. The largest cluster's
majority-base consensus (anchored at the breakpoint end) is the side's
junction-flanking sequence, and its size is the side's supporting read count.
Microhomology = longest suffix of the BCR consensus equal to a prefix of the
ABL1 consensus.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from typing import List, Tuple


def longest_overlap(left: str, right: str) -> Tuple[str, int]:
    """Longest suffix of `left` that equals a prefix of `right`."""
    for i in range(min(len(left), len(right)), 0, -1):
        if left[-i:] == right[:i]:
            return left[-i:], i
    return "", 0


def is_similar(a: str, b: str, min_overlap: int = 10) -> bool:
    if a in b or b in a:
        return True
    for i in range(min(len(a), len(b)), min_overlap - 1, -1):
        if a[-i:] == b[:i] or b[-i:] == a[:i]:
            return True
    return False


def cluster_sequences(seqs: List[str], min_overlap: int = 10) -> List[List[str]]:
    clusters: List[List[str]] = []
    for seq in seqs:
        for cluster in clusters:
            if any(is_similar(seq, m, min_overlap) for m in cluster):
                cluster.append(seq)
                break
        else:
            clusters.append([seq])
    return clusters


def cluster_by_anchor(seqs: List[str], anchor: str, key_n: int = 5, min_overlap: int = 10
                      ) -> List[Tuple[str, List[str]]]:
    buckets: dict = {}
    for s in seqs:
        k = s[-key_n:] if anchor == "end" else s[:key_n]
        buckets.setdefault(k, []).append(s)
    return [(k, cl) for k in buckets for cl in cluster_sequences(buckets[k], min_overlap)]


def build_consensus(cluster: List[str], anchor: str) -> str:
    width = max(len(s) for s in cluster)
    padded = [s.rjust(width, "-") if anchor == "end" else s.ljust(width, "-") for s in cluster]
    out = []
    for i in range(width):
        counts = Counter(p[i] for p in padded)
        counts.pop("-", None)
        out.append(counts.most_common(1)[0][0] if counts else "-")
    cons = "".join(out)
    return cons.lstrip("-") if anchor == "end" else cons.rstrip("-")


@dataclass
class SideConsensus:
    sequence: str = ""
    support: int = 0
    n_clusters: int = 0
    n_reads: int = 0


def side_consensus(seqs: List[str], side: str, key_n: int = 5, min_overlap: int = 10) -> SideConsensus:
    """BCR is anchored at the end (breakpoint on the right), ABL1 at the start."""
    if not seqs:
        return SideConsensus()
    anchor = "end" if side == "bcr" else "start"
    clusters = cluster_by_anchor(seqs, anchor, key_n, min_overlap)
    clusters = sorted(clusters, key=lambda kc: len(kc[1]), reverse=True)  # stable: ties keep order
    best = clusters[0][1]
    return SideConsensus(build_consensus(best, anchor), len(best), len(clusters), len(seqs))


def repeat_at_bcr_end(bcr_seq: str, motif: str) -> bool:
    return bool(bcr_seq and motif) and bcr_seq.endswith(motif * 2)


def repeat_at_abl_start(abl_seq: str, motif: str) -> bool:
    return bool(abl_seq and motif) and abl_seq.startswith(motif * 2)
