"""Step 1 - alignment file integrity checks.

samtools quickcheck (truncation, missing EOF block, corrupt header), optional
index check, optional full decode, and optional chimeric statistics
(supplementary %, SA-tag %, cross-chromosome mates %).
"""

from __future__ import annotations

import csv
import subprocess
from pathlib import Path
from typing import Dict, List, Optional

from rna_mhscan.utils import Sample, Settings, is_cram, log, open_alignment


def quickcheck(path: Path) -> bool:
    if not Path(path).exists():
        return False
    proc = subprocess.run(["samtools", "quickcheck", "-v", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return proc.returncode == 0


def has_index(path: Path) -> bool:
    p = Path(path)
    stem = str(p)[: -len(p.suffix)] if p.suffix else str(p)
    candidates = [f"{p}.crai", f"{stem}.crai", f"{p}.bai", f"{stem}.bai", f"{p}.csi"]
    return any(Path(c).exists() for c in candidates)


def deep_decode(path: Path, reference: Optional[Path]) -> bool:
    """Read every record; catches internal block corruption quickcheck misses."""
    try:
        with open_alignment(path, reference) as fh:
            for _ in fh.fetch(until_eof=True):
                pass
        return True
    except Exception as exc:  # noqa: BLE001 - any decode error means the file is unusable
        log.debug("Full decode failed for %s: %s", path, exc)
        return False


def chimeric_stats(path: Path, reference: Optional[Path]) -> Dict[str, float]:
    total = supp = diffchr = sa = 0
    with open_alignment(path, reference) as fh:
        for r in fh.fetch(until_eof=True):
            total += 1
            if r.is_supplementary:
                supp += 1
            if (r.next_reference_id is not None and r.next_reference_id >= 0
                    and r.next_reference_id != r.reference_id):
                diffchr += 1
            if r.has_tag("SA"):
                sa += 1
    pct = (lambda n: round(100.0 * n / total, 3)) if total else (lambda n: 0.0)
    return {"total": total, "supp_pct": pct(supp), "diffchr_pct": pct(diffchr), "sa_pct": pct(sa)}


def check_file(path: Path, s: Settings, deep: bool, check_index: bool,
               chim_stats: bool) -> Dict[str, object]:
    reasons: List[str] = []
    row: Dict[str, object] = {"file": str(path)}
    if not quickcheck(path):
        reasons.append("quickcheck failed (truncated / missing EOF / corrupt header / not found)")
    else:
        if check_index and not has_index(path):
            reasons.append("index missing (.bai/.crai)")
        if deep and not deep_decode(path, s.reference):
            reasons.append("full decode failed (corrupt block or wrong reference)")
        if chim_stats:
            row.update(chimeric_stats(path, s.reference))
    row["ok"] = "no" if any(r.startswith(("quickcheck", "full decode")) for r in reasons) else "yes"
    row["reasons"] = "; ".join(reasons)
    return row


def run_qc(samples: List[Sample], s: Settings, deep: bool = False, check_index: bool = True,
           chim_stats: bool = False) -> Dict[str, Dict[str, bool]]:
    """Check every alignment file. Returns {sample_id: {"chimeric": ok, "main": ok}}."""
    qc_dir = Path(s.outdir) / "qc"
    qc_dir.mkdir(parents=True, exist_ok=True)
    rows, status = [], {}
    for smp in samples:
        status[smp.sample_id] = {}
        for kind, path in (("chimeric", smp.chimeric_alignment), ("main", smp.main_alignment)):
            if path is None:
                status[smp.sample_id][kind] = False
                continue
            if is_cram(path) and s.reference is None and (deep or chim_stats):
                log.warning("%s is CRAM; pass --reference for full decode/statistics.", path)
            row = check_file(path, s, deep, check_index, chim_stats)
            row = {"sample_id": smp.sample_id, "file_type": kind, **row}
            rows.append(row)
            status[smp.sample_id][kind] = row["ok"] == "yes"
            if row["ok"] != "yes":
                log.warning("[%s] %s alignment failed QC: %s", smp.sample_id, kind, row["reasons"])
            elif row["reasons"]:
                log.info("[%s] %s alignment: %s", smp.sample_id, kind, row["reasons"])

    fields = ["sample_id", "file_type", "file", "ok", "reasons",
              "total", "supp_pct", "diffchr_pct", "sa_pct"]
    with open(qc_dir / "qc_report.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    n_bad = sum(1 for r in rows if r["ok"] != "yes")
    log.info("QC: %d file(s) checked, %d failed. Report: %s", len(rows), n_bad, qc_dir / "qc_report.tsv")
    return status
