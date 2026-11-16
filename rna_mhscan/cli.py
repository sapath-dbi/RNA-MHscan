"""Command-line interface: `rna-mhscan <command> [options]`.

Commands
  run       all steps: qc -> extract -> remap -> call -> annotate (-> igv)
  qc        integrity check of every alignment file
  extract   candidate junction reads (needs qc report or runs without it)
  remap     BWA-MEM re-alignment of extracted reads
  call      junction classification, consensus, microhomology, cross-validation
  annotate  final result table
  igv       IGV batch files (and snapshots with --igv)
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional

from rna_mhscan import __version__
from rna_mhscan.utils import PipelineError, Sample, Settings, log, read_samplesheet, require_tools, setup_logging

STEPS = ["qc", "extract", "remap", "call", "annotate", "igv"]


# ---------------------------------------------------------------------------
# Status file per sample, so steps can be rerun independently
# ---------------------------------------------------------------------------
def _status_path(outdir: Path, sid: str) -> Path:
    p = Path(outdir) / "samples" / sid / "status.txt"
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def set_status(outdir: Path, sid: str, status: str) -> None:
    _status_path(outdir, sid).write_text(status + "\n")


def get_status(outdir: Path, sid: str) -> str:
    p = _status_path(outdir, sid)
    return p.read_text().strip() if p.exists() else "not_run"


# ---------------------------------------------------------------------------
# Steps
# ---------------------------------------------------------------------------
def step_qc(samples: List[Sample], s: Settings, args) -> Dict[str, Dict[str, bool]]:
    from rna_mhscan.qc import run_qc
    require_tools("samtools")
    return run_qc(samples, s, deep=args.deep_qc, check_index=True, chim_stats=args.chimeric_stats)


def _qc_status_from_report(outdir: Path) -> Dict[str, Dict[str, bool]]:
    import csv
    rep = Path(outdir) / "qc" / "qc_report.tsv"
    if not rep.exists():
        return {}
    out: Dict[str, Dict[str, bool]] = {}
    with open(rep) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out.setdefault(r["sample_id"], {})[r["file_type"]] = r["ok"] == "yes"
    return out


def step_extract(samples: List[Sample], s: Settings, qc: Dict[str, Dict[str, bool]]) -> None:
    from rna_mhscan.extract import extract_sample
    require_tools("samtools")
    for smp in samples:
        q = qc.get(smp.sample_id)
        if q is not None and not q.get("chimeric", False):
            log.error("[%s] chimeric alignment failed QC; sample skipped.", smp.sample_id)
            set_status(s.outdir, smp.sample_id, "qc_failed")
            continue
        use_main = smp.main_alignment is not None and (q is None or q.get("main", False))
        if smp.main_alignment is not None and not use_main:
            log.warning("[%s] main alignment failed QC; chimeric-only extraction.", smp.sample_id)
        try:
            res = extract_sample(smp, s, use_main=use_main)
            set_status(s.outdir, smp.sample_id, "extracted" if res["bam"] else "no_candidate_reads")
        except PipelineError as exc:
            log.error("[%s] extraction failed: %s", smp.sample_id, exc)
            set_status(s.outdir, smp.sample_id, "error_extract")


def step_remap(samples: List[Sample], s: Settings) -> None:
    from rna_mhscan.remap import check_bwa_index, remap_sample
    require_tools("samtools", "bwa")
    if s.reference is None:
        raise PipelineError("--reference is required for re-alignment.")
    check_bwa_index(s.reference)
    for smp in samples:
        if get_status(s.outdir, smp.sample_id) != "extracted":
            continue
        bam = Path(s.outdir) / "samples" / smp.sample_id / "extract" / f"{smp.sample_id}_junction_candidates.bam"
        try:
            res = remap_sample(smp.sample_id, bam, s)
            set_status(s.outdir, smp.sample_id, "remapped" if res["records"] else "no_remapped_reads")
        except PipelineError as exc:
            log.error("[%s] re-alignment failed: %s", smp.sample_id, exc)
            set_status(s.outdir, smp.sample_id, "error_remap")


def step_call(samples: List[Sample], s: Settings) -> None:
    from rna_mhscan.call import call_sample
    from rna_mhscan.remap import remapped_paths
    for smp in samples:
        if get_status(s.outdir, smp.sample_id) not in ("remapped", "ok"):
            continue
        bam = remapped_paths(s.outdir, smp.sample_id)
        if bam is None:
            set_status(s.outdir, smp.sample_id, "error_call")
            continue
        try:
            call_sample(smp, bam, s)
            set_status(s.outdir, smp.sample_id, "ok")
        except Exception as exc:  # noqa: BLE001 - one bad sample must not stop the batch
            log.error("[%s] calling failed: %s", smp.sample_id, exc)
            set_status(s.outdir, smp.sample_id, "error_call")


def step_annotate(samples: List[Sample], s: Settings) -> Path:
    from rna_mhscan.annotate import build_row, load_inversions, write_results
    from rna_mhscan.call import load_call
    inv = load_inversions(s.inversions)
    rows = []
    for smp in samples:
        status = get_status(s.outdir, smp.sample_id)
        call = load_call(s.outdir, smp.sample_id) if status == "ok" else None
        rows.append(build_row(smp.sample_id, call, status, s.mmej_min, inv))
    out = Path(s.outdir) / "rna-mhscan_results.tsv"
    write_results(rows, out, with_inversions=s.inversions is not None)
    return out


def step_igv(samples: List[Sample], s: Settings) -> None:
    from rna_mhscan.igv import snapshot
    for smp in samples:
        bam = Path(s.outdir) / "samples" / smp.sample_id / "remap" / f"{smp.sample_id}.remapped.bam"
        if bam.exists():
            try:
                snapshot(smp, bam, s)
            except PipelineError as exc:
                log.error("[%s] IGV failed: %s", smp.sample_id, exc)


# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------
def _common_parser() -> argparse.ArgumentParser:
    d = Settings()
    p = argparse.ArgumentParser(add_help=False)
    g = p.add_argument_group("input / output")
    g.add_argument("--samplesheet", "-s", type=Path, required=True,
                   help="CSV: sample_id, chimeric_alignment, main_alignment, bcr_breakpoint, abl1_breakpoint")
    g.add_argument("--reference", "-r", type=Path, default=None,
                   help="Reference FASTA used for alignment (needs .fai and BWA index)")
    g.add_argument("--outdir", "-o", type=Path, default=d.outdir)
    g.add_argument("--config", type=Path, default=None, help="YAML file with any of these options")
    g.add_argument("--threads", "-t", type=int, default=d.threads)
    g.add_argument("--chrom-bcr", default=d.chrom_bcr, help="BCR chromosome name (default 22)")
    g.add_argument("--chrom-abl1", default=d.chrom_abl1, help="ABL1 chromosome name (default 9)")
    g.add_argument("--verbose", "-v", action="store_true")

    g = p.add_argument_group("qc")
    g.add_argument("--deep-qc", action="store_true", help="Decode every record (slow)")
    g.add_argument("--chimeric-stats", action="store_true",
                   help="Report supplementary / SA-tag / cross-chromosome mate percentages")

    g = p.add_argument_group("extraction")
    g.add_argument("--extract-window", type=int, default=d.extract_window)
    g.add_argument("--min-softclip", type=int, default=d.min_softclip)
    g.add_argument("--keep-intermediate", dest="keep_intermediate", action="store_true", default=True)
    g.add_argument("--no-keep-intermediate", dest="keep_intermediate", action="store_false")

    g = p.add_argument_group("re-alignment")
    g.add_argument("--bwa-args", default=d.bwa_args, help=f"BWA-MEM options (default: '{d.bwa_args}')")

    g = p.add_argument_group("calling")
    g.add_argument("--bp-window", type=int, default=d.bp_window)
    g.add_argument("--read-length", type=int, default=d.read_length)
    g.add_argument("--anchor-nt", type=int, default=d.anchor_nt)
    g.add_argument("--min-overlap", type=int, default=d.min_overlap)
    g.add_argument("--mmej-min", type=int, default=d.mmej_min)
    g.add_argument("--inversions", type=Path, default=None,
                   help="Optional CSV with sample_id, inversion_read_count")

    g = p.add_argument_group("IGV")
    g.add_argument("--igv", action="store_true", help="Take IGV snapshots")
    g.add_argument("--igv-cmd", default=d.igv_cmd, help="IGV launcher, e.g. 'xvfb-run -a igv.sh'")
    g.add_argument("--igv-window", type=int, default=d.igv_window)
    return p


def _apply_config(argv: List[str], parsers: List[argparse.ArgumentParser]) -> None:
    if "--config" not in argv:
        return
    path = Path(argv[argv.index("--config") + 1])
    import yaml
    cfg = yaml.safe_load(path.read_text()) or {}
    cfg = {k.replace("-", "_"): v for k, v in cfg.items()}
    for key in ("samplesheet", "reference", "outdir", "inversions"):
        if cfg.get(key) is not None:
            cfg[key] = Path(cfg[key])
    for p in parsers:
        p.set_defaults(**cfg)
        if "samplesheet" in cfg:
            for a in p._actions:
                if a.dest == "samplesheet":
                    a.required = False


def build_parser(argv: List[str]) -> argparse.ArgumentParser:
    common = _common_parser()
    parser = argparse.ArgumentParser(
        prog="rna-mhscan",
        description="RNA-MHscan: an RNA-based pipeline for detecting microhomology at BCR::ABL1 "
                    "genomic breakpoints from total-RNA hybridization-capture sequencing.")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)
    helps = {
        "run": "run all steps",
        "qc": "check alignment file integrity",
        "extract": "extract candidate junction reads",
        "remap": "re-align candidates with BWA-MEM",
        "call": "call microhomology per sample",
        "annotate": "write the final result table",
        "igv": "write IGV batch files (snapshots with --igv)",
    }
    subs = [sub.add_parser(name, parents=[common], help=h) for name, h in helps.items()]
    _apply_config(argv, subs)
    return parser


def settings_from_args(a) -> Settings:
    return Settings(
        reference=a.reference, outdir=a.outdir, threads=a.threads,
        chrom_bcr=str(a.chrom_bcr), chrom_abl1=str(a.chrom_abl1),
        extract_window=a.extract_window, min_softclip=a.min_softclip, bwa_args=a.bwa_args,
        bp_window=a.bp_window, read_length=a.read_length, anchor_nt=a.anchor_nt,
        min_overlap=a.min_overlap, mmej_min=a.mmej_min, igv=a.igv, igv_cmd=a.igv_cmd,
        igv_window=a.igv_window, inversions=a.inversions, keep_intermediate=a.keep_intermediate,
    )


def main(argv: Optional[List[str]] = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    args = build_parser(argv).parse_args(argv)
    s = settings_from_args(args)
    setup_logging(s.outdir, args.verbose)
    try:
        samples = read_samplesheet(args.samplesheet)
        log.info("RNA-MHscan %s: %d sample(s), output in %s", __version__, len(samples), s.outdir)
        cmd = args.command
        if cmd in ("run", "qc"):
            qc = step_qc(samples, s, args)
        else:
            qc = _qc_status_from_report(s.outdir)
        if cmd in ("run", "extract"):
            step_extract(samples, s, qc)
        if cmd in ("run", "remap"):
            step_remap(samples, s)
        if cmd in ("run", "call"):
            step_call(samples, s)
        if cmd in ("run", "annotate", "call"):
            step_annotate(samples, s)
        if cmd == "igv" or (cmd == "run" and s.reference is not None):
            step_igv(samples, s)
        return 0
    except PipelineError as exc:
        log.error("%s", exc)
        return 1


if __name__ == "__main__":
    sys.exit(main())
