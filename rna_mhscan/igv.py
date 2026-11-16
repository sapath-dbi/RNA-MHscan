"""Step 6 (optional) - IGV batch files and snapshots of the re-aligned reads.

A batch file is always
written; snapshots are taken only with --igv (IGV needs a display; on a server
use --igv-cmd "xvfb-run -a igv.sh").
"""

from __future__ import annotations

import shlex
from pathlib import Path

from rna_mhscan.utils import Sample, Settings, log, run


def write_batch(smp: Sample, bam: Path, s: Settings) -> Path:
    igv_dir = Path(s.outdir) / "igv"
    igv_dir.mkdir(parents=True, exist_ok=True)
    w = s.igv_window
    r_bcr = f"{s.chrom_bcr}:{smp.bcr_breakpoint - w}-{smp.bcr_breakpoint + w}"
    r_abl = f"{s.chrom_abl1}:{smp.abl1_breakpoint - w}-{smp.abl1_breakpoint + w}"
    batch = igv_dir / f"{smp.sample_id}_igv_batch.txt"
    batch.write_text(
        f"genome {Path(s.reference).resolve()}\n"
        f"load {Path(bam).resolve()}\n"
        f"snapshotDirectory {igv_dir.resolve()}\n"
        f"goto {r_bcr}\nsort base\nsnapshot {smp.sample_id}_BCR.png\n"
        f"goto {r_abl}\nsort base\nsnapshot {smp.sample_id}_ABL1.png\n"
        "exit\n"
    )
    return batch


def snapshot(smp: Sample, bam: Path, s: Settings) -> None:
    batch = write_batch(smp, bam, s)
    if s.igv:
        run([*shlex.split(s.igv_cmd), "-b", batch])
        log.info("[%s] IGV snapshots written.", smp.sample_id)
