"""Shared helpers: samplesheet, settings, logging, external commands, output paths."""

from __future__ import annotations

import csv
import logging
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional

log = logging.getLogger("rna_mhscan")

REQUIRED_COLUMNS = ("sample_id", "chimeric_alignment", "bcr_breakpoint", "abl1_breakpoint")
OPTIONAL_COLUMNS = ("main_alignment",)


class PipelineError(RuntimeError):
    """Raised for user-facing errors (bad input, missing tool, failed command)."""


# ---------------------------------------------------------------------------
# Settings: every threshold in one place. Defaults = values used in the manuscript.
# ---------------------------------------------------------------------------
@dataclass
class Settings:
    reference: Optional[Path] = None
    outdir: Path = Path("rna-mhscan_out")
    threads: int = 8
    chrom_bcr: str = "22"
    chrom_abl1: str = "9"
    extract_window: int = 5          # bp around each breakpoint used to pull candidate reads
    min_softclip: int = 10           # longest single soft-clip block must be >= this
    bwa_args: str = "-Y -T 0 -B 6 -O 5 -E 2 -L 2,2 -K 15"
    bp_window: int = 30              # breakpoint +/- window for the read-span filter
    read_length: int = 146           # read span used by the window filter
    anchor_nt: int = 5               # breakpoint-proximal nt used to bucket reads before clustering
    min_overlap: int = 10            # suffix-prefix overlap needed to join a cluster
    mmej_min: int = 3                # microhomology length called MMEJ+
    igv: bool = False                # take IGV snapshots
    igv_cmd: str = "igv.sh"          # IGV launcher (prefix with xvfb-run if headless)
    igv_window: int = 1              # bp around each breakpoint shown in the snapshot
    inversions: Optional[Path] = None
    keep_intermediate: bool = True


# ---------------------------------------------------------------------------
# Samplesheet
# ---------------------------------------------------------------------------
@dataclass
class Sample:
    sample_id: str
    chimeric_alignment: Path
    bcr_breakpoint: int
    abl1_breakpoint: int
    main_alignment: Optional[Path] = None
    notes: List[str] = field(default_factory=list)


def _parse_position(value: str, column: str, row_num: int) -> int:
    value = (value or "").strip().replace(",", "")
    if not value.isdigit():
        raise PipelineError(
            f"Samplesheet row {row_num}: '{column}' must be a positive integer "
            f"(1-based position), got '{value}'."
        )
    return int(value)


def read_samplesheet(path: Path) -> List[Sample]:
    """Read the samplesheet. Relative file paths are resolved against its folder."""
    path = Path(path)
    if not path.exists():
        raise PipelineError(f"Samplesheet not found: {path}")
    base = path.resolve().parent
    samples: List[Sample] = []
    seen = set()
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        cols = [c.strip() for c in (reader.fieldnames or [])]
        missing = [c for c in REQUIRED_COLUMNS if c not in cols]
        if missing:
            raise PipelineError(
                f"Samplesheet {path} is missing column(s): {', '.join(missing)}. "
                f"Required: {', '.join(REQUIRED_COLUMNS)}; optional: main_alignment."
            )
        for row_num, row in enumerate(reader, start=2):
            row = {k.strip(): (v or "").strip() for k, v in row.items() if k}
            if not any(row.values()):
                continue
            sid = row["sample_id"]
            if not sid:
                raise PipelineError(f"Samplesheet row {row_num}: empty sample_id.")
            if sid in seen:
                raise PipelineError(f"Samplesheet row {row_num}: duplicate sample_id '{sid}'.")
            seen.add(sid)

            def resolve(p: str) -> Optional[Path]:
                if not p:
                    return None
                q = Path(p).expanduser()
                return q if q.is_absolute() else (base / q)

            chim = resolve(row["chimeric_alignment"])
            if chim is None:
                raise PipelineError(f"Samplesheet row {row_num}: chimeric_alignment is empty.")
            samples.append(
                Sample(
                    sample_id=sid,
                    chimeric_alignment=chim,
                    main_alignment=resolve(row.get("main_alignment", "")),
                    bcr_breakpoint=_parse_position(row["bcr_breakpoint"], "bcr_breakpoint", row_num),
                    abl1_breakpoint=_parse_position(row["abl1_breakpoint"], "abl1_breakpoint", row_num),
                )
            )
    if not samples:
        raise PipelineError(f"Samplesheet {path} contains no samples.")
    return samples


# ---------------------------------------------------------------------------
# Output layout
# ---------------------------------------------------------------------------
def sample_dir(outdir: Path, sample_id: str, step: str) -> Path:
    d = Path(outdir) / "samples" / sample_id / step
    d.mkdir(parents=True, exist_ok=True)
    return d


# ---------------------------------------------------------------------------
# External commands
# ---------------------------------------------------------------------------
def require_tools(*names: str) -> None:
    missing = [n for n in names if shutil.which(n) is None]
    if missing:
        raise PipelineError(
            f"Required program(s) not found on PATH: {', '.join(missing)}. "
            "Activate the conda environment (conda activate rna-mhscan)."
        )


def run(cmd: List[str], stdout_path: Optional[Path] = None) -> None:
    """Run a command (argument list, no shell). Raise PipelineError with stderr on failure."""
    log.debug("RUN %s", " ".join(map(str, cmd)))
    cmd = [str(c) for c in cmd]
    if stdout_path is not None:
        with open(stdout_path, "wb") as out:
            proc = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE)
    else:
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        err = proc.stderr.decode(errors="replace").strip().splitlines()[-5:]
        raise PipelineError(
            f"Command failed (exit {proc.returncode}): {' '.join(cmd)}\n  " + "\n  ".join(err)
        )


def is_cram(path: Path) -> bool:
    return str(path).lower().endswith(".cram")


def open_alignment(path: Path, reference: Optional[Path]):
    """Open BAM/CRAM with pysam; CRAM is decoded with the given reference."""
    import pysam

    kwargs = {}
    if is_cram(path):
        if reference is None:
            raise PipelineError(f"{path} is a CRAM file; --reference is required to decode it.")
        kwargs["reference_filename"] = str(reference)
    return pysam.AlignmentFile(str(path), "rb" if not is_cram(path) else "rc", **kwargs)


def setup_logging(outdir: Optional[Path], verbose: bool = False) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s", "%H:%M:%S")
    log.setLevel(logging.DEBUG)
    log.handlers.clear()
    sh = logging.StreamHandler()
    sh.setLevel(level)
    sh.setFormatter(fmt)
    log.addHandler(sh)
    if outdir is not None:
        Path(outdir).mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(Path(outdir) / "rna-mhscan.log")
        fh.setLevel(logging.DEBUG)
        fh.setFormatter(fmt)
        log.addHandler(fh)
