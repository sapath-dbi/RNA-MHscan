"""Step 4 - per-sample calling: classify -> sequences -> consensus -> microhomology -> cross-validation.

Intermediate files are written to <outdir>/samples/<id>/calls/ for audit:
  <id>_bcr.bam, <id>_abl.bam                       junction reads per side
  <id>_bcr_matched_seq.txt, <id>_abl_matched_seq.txt   read name, aligned sequence
  <id>_bcr_softclip_seq.txt, <id>_abl_softclip_seq.txt read name, CIGAR, soft-clip
  <id>.call.json                                    all values used by `annotate`
"""

from __future__ import annotations

import json
from dataclasses import asdict
from pathlib import Path
from typing import Dict

from rna_mhscan.classify import split_junction_reads, write_reads
from rna_mhscan.crossvalidate import cross_validate
from rna_mhscan.microhomology import (longest_overlap, repeat_at_abl_start, repeat_at_bcr_end,
                                    side_consensus)
from rna_mhscan.sequences import extract_side, write_table
from rna_mhscan.utils import Sample, Settings, log, sample_dir


def call_sample(smp: Sample, remapped_bam: Path, s: Settings) -> Dict[str, object]:
    sid = smp.sample_id
    wd = sample_dir(s.outdir, sid, "calls")

    bcr_reads, abl_reads = split_junction_reads(remapped_bam, s.chrom_bcr, s.chrom_abl1)
    write_reads(bcr_reads, remapped_bam, wd / f"{sid}_bcr.bam")
    write_reads(abl_reads, remapped_bam, wd / f"{sid}_abl.bam")

    bcr_m, bcr_s = extract_side(bcr_reads, "bcr", smp.bcr_breakpoint, s.bp_window, s.read_length)
    abl_m, abl_s = extract_side(abl_reads, "abl", smp.abl1_breakpoint, s.bp_window, s.read_length)
    write_table(bcr_m, wd / f"{sid}_bcr_matched_seq.txt")
    write_table(abl_m, wd / f"{sid}_abl_matched_seq.txt")
    write_table(bcr_s, wd / f"{sid}_bcr_softclip_seq.txt")
    write_table(abl_s, wd / f"{sid}_abl_softclip_seq.txt")

    bcr_seqs = [m for _, m in bcr_m]
    abl_seqs = [m for _, m in abl_m]
    bcr = side_consensus(bcr_seqs, "bcr", s.anchor_nt, s.min_overlap)
    abl = side_consensus(abl_seqs, "abl", s.anchor_nt, s.min_overlap)

    mh_seq, mh_len = longest_overlap(bcr.sequence, abl.sequence)
    bcr_rep = repeat_at_bcr_end(bcr.sequence, mh_seq) if mh_len else False
    abl_rep = repeat_at_abl_start(abl.sequence, mh_seq) if mh_len else False

    cv = cross_validate(bcr_seqs, [x[2] for x in bcr_s], abl_seqs, [x[2] for x in abl_s], mh_seq)

    result = {
        "sample_id": sid,
        "bcr_breakpoint": smp.bcr_breakpoint,
        "abl1_breakpoint": smp.abl1_breakpoint,
        "mh_seq": mh_seq,
        "mh_length": mh_len,
        "bcr_adjacent_repeat": bcr_rep,
        "abl1_adjacent_repeat": abl_rep,
        "bcr_consensus": bcr.sequence,
        "abl1_consensus": abl.sequence,
        "bcr_support_reads": bcr.support,
        "abl1_support_reads": abl.support,
        "bcr_reads_in_window": bcr.n_reads,
        "abl1_reads_in_window": abl.n_reads,
        "crossval": asdict(cv),
    }
    (wd / f"{sid}.call.json").write_text(json.dumps(result, indent=2))
    log.info("[%s] microhomology '%s' (%d bp); support BCR=%d ABL1=%d; tandem flag=%s",
             sid, mh_seq, mh_len, bcr.support, abl.support, cv.tandem_dup_flag)
    return result


def load_call(outdir: Path, sample_id: str):
    p = Path(outdir) / "samples" / sample_id / "calls" / f"{sample_id}.call.json"
    return json.loads(p.read_text()) if p.exists() else None
