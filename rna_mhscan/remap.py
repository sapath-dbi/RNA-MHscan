"""Step 3 - BWA-MEM re-alignment of candidate junction reads.

Candidate records -> FASTQ
(samtools fastq; secondary and supplementary records excluded by default) ->
BWA-MEM with the manuscript settings -> keep header + soft-clipped records.

Two BAMs are written:
- <id>.remapped.bwa_order.bam : records in BWA output order (used for calling,
  so cluster tie-breaking follows BWA output order);
- <id>.remapped.bam (+ .bai)  : coordinate-sorted and indexed (for IGV).
"""

from __future__ import annotations

import shlex
from pathlib import Path
from typing import Dict, Optional

import pysam

from rna_mhscan.utils import PipelineError, Settings, log, run, sample_dir


def check_bwa_index(reference: Path) -> None:
    missing = [ext for ext in (".amb", ".ann", ".bwt", ".pac", ".sa")
               if not Path(str(reference) + ext).exists()]
    if missing:
        raise PipelineError(
            f"BWA index not found for {reference} (missing {', '.join(missing)}). "
            f"Build it once with: bwa index {reference}"
        )


def remap_sample(sample_id: str, candidates_bam: Path, s: Settings) -> Dict[str, object]:
    if s.reference is None:
        raise PipelineError("--reference is required for re-alignment.")
    wd = sample_dir(s.outdir, sample_id, "remap")
    fastq = wd / f"{sample_id}_junction_candidates.fastq"
    raw_sam = wd / f"{sample_id}_bwa.sam"
    bwa_order = wd / f"{sample_id}.remapped.bwa_order.bam"
    sorted_bam = wd / f"{sample_id}.remapped.bam"

    run(["samtools", "fastq", "-@", s.threads, "-o", fastq, candidates_bam])
    if fastq.stat().st_size == 0:
        log.warning("[%s] no reads to re-align.", sample_id)
        return {"sample_id": sample_id, "bam": None, "bwa_order_bam": None, "records": 0}

    run(["bwa", "mem", *shlex.split(s.bwa_args), "-t", s.threads, s.reference, fastq],
        stdout_path=raw_sam)

    kept = 0
    with pysam.AlignmentFile(str(raw_sam), "r") as fh, \
            pysam.AlignmentFile(str(bwa_order), "wb", template=fh) as out:
        for r in fh.fetch(until_eof=True):
            if r.cigarstring and "S" in r.cigarstring:   # keep soft-clipped records only
                out.write(r)
                kept += 1
    run(["samtools", "sort", "-@", s.threads, "-o", sorted_bam, bwa_order])
    run(["samtools", "index", sorted_bam])
    if not s.keep_intermediate:
        raw_sam.unlink(missing_ok=True)
        fastq.unlink(missing_ok=True)
    log.info("[%s] re-alignment: %d soft-clipped records.", sample_id, kept)
    return {"sample_id": sample_id, "bam": sorted_bam, "bwa_order_bam": bwa_order, "records": kept}


def remapped_paths(outdir: Path, sample_id: str) -> Optional[Path]:
    p = Path(outdir) / "samples" / sample_id / "remap" / f"{sample_id}.remapped.bwa_order.bam"
    return p if p.exists() else None
