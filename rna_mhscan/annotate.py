"""Step 5 - final result table.

One row per samplesheet sample, header on line 1, plain ASCII column names.
Column meanings: docs/output_columns.md.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, List, Optional

from rna_mhscan.utils import PipelineError, log

COLUMNS = [
    "sample_id", "status", "mmej_call",
    "mh_seq", "mh_length", "mh_ge2", "mh_ge3",
    "tandem_dup_flag", "softclip_shared_seq", "softclip_shared_length",
    "bcr_adjacent_repeat", "abl1_adjacent_repeat", "adjacent_repeat",
    "bcr_support_reads", "abl1_support_reads", "min_support_reads",
    "bcr_breakpoint", "abl1_breakpoint", "bcr_consensus", "abl1_consensus",
    "inversion_status", "inversion_support_reads",
]


def _yn(x: bool) -> str:
    return "yes" if x else "no"


def load_inversions(path: Optional[Path]) -> Dict[str, int]:
    """Optional table with columns sample_id, inversion_read_count (exact sample_id match)."""
    if path is None:
        return {}
    out = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames or "sample_id" not in reader.fieldnames \
                or "inversion_read_count" not in reader.fieldnames:
            raise PipelineError(f"{path} needs columns sample_id and inversion_read_count.")
        for row in reader:
            try:
                out[row["sample_id"].strip()] = int(row["inversion_read_count"])
            except (TypeError, ValueError):
                continue
    return out


def build_row(sample_id: str, call: Optional[dict], status: str, mmej_min: int,
              inversions: Dict[str, int]) -> Dict[str, object]:
    row: Dict[str, object] = {c: "" for c in COLUMNS}
    row["sample_id"] = sample_id
    row["status"] = status
    if inversions:
        row["inversion_status"] = "inversion" if sample_id in inversions else "no"
        row["inversion_support_reads"] = inversions.get(sample_id, 0)
    if call is None:
        row["mmej_call"] = "no_call"
        return row

    cv = call["crossval"]
    mh_len = int(call["mh_length"])
    flag = bool(cv["tandem_dup_flag"])
    shared = cv["shared_seq"] or ""
    # Original rule: >=2 / >=3 bp, forced to "no" when the tandem-duplication flag is set.
    ge2 = mh_len >= 2 and not flag
    ge3 = mh_len >= mmej_min and not flag
    one_side_missing = call["bcr_support_reads"] == 0 or call["abl1_support_reads"] == 0

    # Two adjacent copies of the shared motif (tandem_dup_flag) are MMEJ-: MMEJ repair
    # retains a single copy of the microhomology at the junction.
    if one_side_missing:
        mmej = "no_call"
    else:
        mmej = "MMEJ+" if ge3 else "MMEJ-"

    row.update({
        "mmej_call": mmej,
        "mh_seq": call["mh_seq"],
        "mh_length": mh_len,
        "mh_ge2": _yn(ge2),
        "mh_ge3": _yn(ge3),
        "tandem_dup_flag": _yn(flag),
        "softclip_shared_seq": shared,
        "softclip_shared_length": len(shared) if shared else "",
        "bcr_adjacent_repeat": _yn(call["bcr_adjacent_repeat"]),
        "abl1_adjacent_repeat": _yn(call["abl1_adjacent_repeat"]),
        "adjacent_repeat": _yn(call["bcr_adjacent_repeat"] or call["abl1_adjacent_repeat"]),
        "bcr_support_reads": call["bcr_support_reads"],
        "abl1_support_reads": call["abl1_support_reads"],
        "min_support_reads": min(call["bcr_support_reads"], call["abl1_support_reads"]),
        "bcr_breakpoint": call["bcr_breakpoint"],
        "abl1_breakpoint": call["abl1_breakpoint"],
        "bcr_consensus": call["bcr_consensus"],
        "abl1_consensus": call["abl1_consensus"],
    })
    return row


def write_results(rows: List[Dict[str, object]], path: Path, with_inversions: bool) -> None:
    cols = COLUMNS if with_inversions else [c for c in COLUMNS if not c.startswith("inversion")]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    calls = [r["mmej_call"] for r in rows]
    n_tandem = sum(1 for r in rows if r.get("tandem_dup_flag") == "yes")
    log.info("Results: %s (%d samples: %d MMEJ+, %d MMEJ- [%d with two motif copies], %d no_call)",
             path, len(rows), calls.count("MMEJ+"), calls.count("MMEJ-"), n_tandem,
             calls.count("no_call"))
