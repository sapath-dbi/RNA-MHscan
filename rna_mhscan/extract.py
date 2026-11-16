"""Step 2 - candidate junction read extraction.

The chimeric and main STAR alignments are processed independently:

1. reads overlapping BCR and ABL1 breakpoint +/- extract_window are pulled from each file;
2. candidates are soft-clipped reads on the BCR/ABL1 chromosomes whose mate is
   - chimeric file: on the other fusion chromosome (cross-chromosome pair),
   - main file:     on either fusion chromosome, including the same one;
3. ALL records of the candidate read names (mates, supplementary segments) are
   retrieved from the file they were found in, and the two sets are merged;
4. records are kept only if their longest single soft-clip is >= min_softclip
   and the CIGAR has no reference skip (N).
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, Optional, Set

import pysam

from rna_mhscan.qc import has_index
from rna_mhscan.utils import PipelineError, Sample, Settings, log, open_alignment, run, sample_dir

_SOFTCLIP_RE = re.compile(r"(\d+)S")


def max_softclip(cigar: Optional[str]) -> int:
    """Length of the longest single soft-clip block (e.g. 19S20M103S -> 103)."""
    if not cigar:
        return 0
    return max((int(n) for n in _SOFTCLIP_RE.findall(cigar)), default=0)


def keep_after_filter(cigar: Optional[str], min_softclip: int) -> bool:
    """Final read filter: longest soft-clip >= min_softclip and no 'N' (spliced) operation."""
    return bool(cigar) and max_softclip(cigar) >= min_softclip and "N" not in cigar


def is_candidate(read: pysam.AlignedSegment, source: str, chroms: Set[str]) -> bool:
    """Candidate-read rule.

    Chimeric file: read and mate on the two different fusion chromosomes.
    Main file: read on a fusion chromosome, mate on either fusion chromosome.
    """
    if read.is_unmapped or not read.cigarstring or "S" not in read.cigarstring:
        return False
    rname = read.reference_name
    if rname not in chroms:
        return False
    if read.mate_is_unmapped or read.next_reference_id is None or read.next_reference_id < 0:
        return False
    mate = read.next_reference_name
    if source == "chimeric":
        return mate in chroms and mate != rname
    return mate in chroms  # main file: same chromosome ('=') or the fusion partner


def _ensure_index(path: Path, workdir: Path) -> Optional[Path]:
    """Return an index path to use. Builds one in workdir if the input has none."""
    if has_index(path):
        return None
    idx = workdir / (Path(path).name + (".crai" if str(path).lower().endswith(".cram") else ".bai"))
    if not idx.exists():
        log.info("No index for %s; building %s", path, idx)
        run(["samtools", "index", path, idx])
    return idx


def _candidate_names(path: Path, s: Settings, smp: Sample, source: str, workdir: Path) -> Set[str]:
    chroms = {s.chrom_bcr, s.chrom_abl1}
    idx = _ensure_index(path, workdir)
    names: Set[str] = set()
    fh = open_alignment(path, s.reference) if not idx else _open_with_index(path, s, idx)
    with fh:
        refs = set(fh.references)
        for chrom, bp in ((s.chrom_bcr, smp.bcr_breakpoint), (s.chrom_abl1, smp.abl1_breakpoint)):
            if chrom not in refs:
                raise PipelineError(
                    f"[{smp.sample_id}] chromosome '{chrom}' not in {path}. "
                    f"Use --chrom-bcr/--chrom-abl1 to match the reference naming (e.g. chr22/chr9)."
                )
            start0 = max(bp - s.extract_window - 1, 0)   # 1-based bp-w .. bp+w inclusive
            for r in fh.fetch(chrom, start0, bp + s.extract_window):
                if is_candidate(r, source, chroms):
                    names.add(r.query_name)
    return names


def _open_with_index(path: Path, s: Settings, idx: Path) -> pysam.AlignmentFile:
    kw = {"index_filename": str(idx)}
    if str(path).lower().endswith(".cram"):
        if s.reference is None:
            raise PipelineError(f"{path} is a CRAM file; --reference is required.")
        kw["reference_filename"] = str(s.reference)
        return pysam.AlignmentFile(str(path), "rc", **kw)
    return pysam.AlignmentFile(str(path), "rb", **kw)


def _write_records_by_name(path: Path, names: Set[str], out_bam: Path, s: Settings,
                           idx: Optional[Path]) -> int:
    """Write every record whose name is in `names` (full scan, like samtools view -N)."""
    n = 0
    fh = open_alignment(path, s.reference) if not idx else _open_with_index(path, s, idx)
    with fh, pysam.AlignmentFile(str(out_bam), "wb", template=fh) as out:
        for r in fh.fetch(until_eof=True):
            if r.query_name in names:
                out.write(r)
                n += 1
    return n


def extract_sample(smp: Sample, s: Settings, use_main: bool = True) -> Dict[str, object]:
    """Run extraction for one sample. Returns a summary dict; the output BAM path is in 'bam'."""
    wd = sample_dir(s.outdir, smp.sample_id, "extract")
    sid = smp.sample_id
    sources = [("chimeric", smp.chimeric_alignment)]
    if use_main and smp.main_alignment is not None:
        sources.append(("main", smp.main_alignment))
    elif smp.main_alignment is None:
        log.info("[%s] no main alignment given; chimeric-only extraction.", sid)

    per_source_bams = []
    summary: Dict[str, object] = {"sample_id": sid}
    for source, path in sources:
        names = _candidate_names(path, s, smp, source, wd)
        summary[f"{source}_candidate_reads"] = len(names)
        (wd / f"{sid}_candidate_names_{source}.txt").write_text("\n".join(sorted(names)) + ("\n" if names else ""))
        if not names:
            continue
        bam = wd / f"{sid}_records_{source}.bam"
        idx = _ensure_index(path, wd)
        summary[f"{source}_records"] = _write_records_by_name(path, names, bam, s, idx)
        per_source_bams.append(bam)

    if not per_source_bams:
        log.warning("[%s] no candidate junction reads found.", sid)
        summary["bam"] = None
        summary["kept_records"] = 0
        return summary

    merged = wd / f"{sid}_records_merged.bam"
    if len(per_source_bams) == 2:
        run(["samtools", "merge", "-f", merged, *per_source_bams])
    else:
        merged.write_bytes(per_source_bams[0].read_bytes())
    merged_sorted = wd / f"{sid}_records_merged.sorted.bam"
    run(["samtools", "sort", "-@", s.threads, "-o", merged_sorted, merged])

    final = wd / f"{sid}_junction_candidates.unsorted.bam"
    kept = 0
    with pysam.AlignmentFile(str(merged_sorted), "rb") as fh, \
            pysam.AlignmentFile(str(final), "wb", template=fh) as out:
        for r in fh.fetch(until_eof=True):
            if keep_after_filter(r.cigarstring, s.min_softclip):
                out.write(r)
                kept += 1
    final_sorted = wd / f"{sid}_junction_candidates.bam"
    run(["samtools", "sort", "-@", s.threads, "-o", final_sorted, final])
    run(["samtools", "index", final_sorted])
    final.unlink()
    if not s.keep_intermediate:
        for p in [merged, merged_sorted, *per_source_bams]:
            p.unlink(missing_ok=True)
    summary["kept_records"] = kept
    summary["bam"] = final_sorted if kept else None
    log.info("[%s] extraction: %s candidate records kept after soft-clip/N filter.", sid, kept)
    return summary
