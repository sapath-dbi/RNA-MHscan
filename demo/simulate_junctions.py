#!/usr/bin/env python3
"""Build the RNA-MHscan demo dataset.

The demo contains three small BCR::ABL1 fusion samples whose correct answer is
known in advance, so you can check that the pipeline gives the right call:

  DEMO1_MMEJpos_GAGTG  K562-like junction. BCR and ABL1 both contain GAGTG at
                       the break; ONE copy is kept in the fusion
                       ...GGCCGCTGTG GAGTG GGTTTTTATC...      -> 5 bp, MMEJ+
  DEMO2_tandem_AGG     BCR ends with AGG and ABL1 starts with AGG; BOTH copies
                       are kept in the fusion
                       ...AAGTTTCTCG AGG AGG CTGAATAATA...    -> MMEJ-
                       (looks like 3 bp microhomology; RNA-MHscan flags the
                       two adjacent copies)
  DEMO3_blunt          nothing shared at the junction
                       ...GTCAGGTCC GATTTACAGT...              -> 0 bp, MMEJ-

The junction sequences are taken from the K562 and "Sample 2" examples in the
manuscript's supplementary figures; the flanking sequence is random, and the
reference (ref/demo_ref.fa, contigs "22" and "9", 30 kb each) is NOT GRCh37.

For each sample this writes
  data/<sample>.Chimeric.bam  30 read pairs spanning the junction (stand-in for
                              STAR Chimeric.out), aligned with BWA-MEM -Y
  data/<sample>.Aligned.bam   60 normal read pairs around both breakpoints (stand-
                              in for STAR Aligned.out); 8 carry a short 8 bp
                              soft-clip that the pipeline must filter out.
                              DEMO3 has no Aligned.bam (chimeric-only mode).
and samplesheet.csv with the breakpoints.

Usage:  python demo/simulate_junctions.py [--outdir demo]
Needs:  bwa and samtools on PATH.
"""

from __future__ import annotations

import argparse
import random
import subprocess
from pathlib import Path

READ_LEN = 146
FRAG_LEN = 400
N_JUNCTION_PAIRS = 30
N_WT_PAIRS = 30
CONTIG_LEN = 30_000
COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


# Per sample: BCR sequence up to the break (chr22), what follows it on chr22,
# what precedes the ABL1 part on chr9, and the ABL1 sequence from the break (chr9).
# Fusion = BCR_left + ABL1_right.
CASES = {
    # K562 (Supplementary Figure S2): GAGTG shared, one copy retained
    "DEMO1_MMEJpos_GAGTG": dict(
        site=7_000,
        bcr_left="GGCCGCTGTGGAGTG", bcr_right="TTTGTGCTGG",
        abl_left="CAATACATTTTAGAGTG", abl_right="GGTTTTTATC"),
    # Supplementary Figure SR2, Sample 2: AGG at both breakpoints, both retained
    "DEMO2_tandem_AGG": dict(
        site=15_000,
        bcr_left="GCCAAGTTTCTCGAGG", bcr_right="CCGGGCCGCA",
        abl_left="TTCTTTTTTA", abl_right="AGGCTGAATAATA"),
    # Blunt join, nothing shared
    "DEMO3_blunt": dict(
        site=23_000,
        bcr_left="GTCAGGTCC", bcr_right="TACTTGAC",
        abl_left="AGTCATCAT", abl_right="GATTTACAGTTA"),
}


def build_reference(rng: random.Random):
    r22 = [rng.choice("ACGT") for _ in range(CONTIG_LEN)]
    r9 = [rng.choice("ACGT") for _ in range(CONTIG_LEN)]
    joins = {}
    for name, c in CASES.items():
        s = c["site"]
        b = s                                   # BCR keeps r22[:b]
        r22[b - len(c["bcr_left"]):b] = list(c["bcr_left"])
        r22[b:b + len(c["bcr_right"])] = list(c["bcr_right"])
        a = s                                   # ABL1 keeps r9[a:]
        r9[a - len(c["abl_left"]):a] = list(c["abl_left"])
        r9[a:a + len(c["abl_right"])] = list(c["abl_right"])
        joins[name] = (b, a)
    return "".join(r22), "".join(r9), joins


def write_fastq_pair(pairs, r1_path: Path, r2_path: Path) -> None:
    q = "I" * READ_LEN
    with open(r1_path, "w") as f1, open(r2_path, "w") as f2:
        for name, r1, r2 in pairs:
            f1.write(f"@{name}/1\n{r1}\n+\n{q}\n")
            f2.write(f"@{name}/2\n{r2}\n+\n{q}\n")


def junction_pairs(sample, r22, r9, b, a, rng):
    """Read pairs from the fused molecule; one read of each pair spans the junction."""
    fused = r22[:b] + r9[a:]
    pairs = []
    for i in range(N_JUNCTION_PAIRS):
        off = rng.randint(35, READ_LEN - 35)       # junction position inside the spanning read
        if i % 2 == 0:                             # read 1 spans, mate downstream in ABL1
            start = b - off
            frag = fused[start:start + FRAG_LEN]
        else:                                      # read 2 spans, mate upstream in BCR
            end = b + (READ_LEN - off)
            frag = fused[end - FRAG_LEN:end]
        pairs.append((f"{sample}_J{i}", frag[:READ_LEN], revcomp(frag[-READ_LEN:])))
    return pairs


def wildtype_pairs(sample, ref, site, tag, rng):
    pairs = []
    for i in range(N_WT_PAIRS):
        start = site - rng.randint(20, READ_LEN - 20)
        frag = ref[start:start + FRAG_LEN]
        r1 = frag[:READ_LEN]
        if i < 4:   # 8 random bases at the end -> short soft-clip (< 10 bp), must be filtered
            r1 = r1[:-8] + "".join(rng.choice("ACGT") for _ in range(8))
        pairs.append((f"{sample}_WT{tag}{i}", r1, revcomp(frag[-READ_LEN:])))
    return pairs


def align(ref: Path, r1: Path, r2: Path, out_bam: Path, rg: str) -> None:
    sam = out_bam.with_suffix(".sam")
    with open(sam, "wb") as fh:
        subprocess.run(["bwa", "mem", "-Y", "-t", "2", "-R", f"@RG\\tID:{rg}\\tSM:{rg}",
                        str(ref), str(r1), str(r2)], stdout=fh, stderr=subprocess.DEVNULL, check=True)
    subprocess.run(["samtools", "sort", "-o", str(out_bam), str(sam)], check=True, stderr=subprocess.DEVNULL)
    subprocess.run(["samtools", "index", str(out_bam)], check=True)
    for p in (sam, r1, r2):
        p.unlink()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parent)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    rng = random.Random(args.seed)

    ref_dir, data_dir = args.outdir / "ref", args.outdir / "data"
    ref_dir.mkdir(parents=True, exist_ok=True)
    data_dir.mkdir(parents=True, exist_ok=True)

    r22, r9, joins = build_reference(rng)
    ref = ref_dir / "demo_ref.fa"
    with open(ref, "w") as fh:
        for name, seq in (("22", r22), ("9", r9)):
            fh.write(f">{name}\n")
            fh.writelines(seq[i:i + 60] + "\n" for i in range(0, len(seq), 60))
    subprocess.run(["samtools", "faidx", str(ref)], check=True)
    subprocess.run(["bwa", "index", str(ref)], check=True, stderr=subprocess.DEVNULL)

    rows = ["sample_id,chimeric_alignment,main_alignment,bcr_breakpoint,abl1_breakpoint"]
    for sample, (b, a) in joins.items():
        write_fastq_pair(junction_pairs(sample, r22, r9, b, a, rng), data_dir / "j_1.fq", data_dir / "j_2.fq")
        chim = data_dir / f"{sample}.Chimeric.bam"
        align(ref, data_dir / "j_1.fq", data_dir / "j_2.fq", chim, sample)

        main_rel = ""
        if sample != "DEMO3_blunt":
            wp = wildtype_pairs(sample, r22, b, "bcr", rng) + wildtype_pairs(sample, r9, a, "abl", rng)
            write_fastq_pair(wp, data_dir / "w_1.fq", data_dir / "w_2.fq")
            main = data_dir / f"{sample}.Aligned.bam"
            align(ref, data_dir / "w_1.fq", data_dir / "w_2.fq", main, sample)
            main_rel = f"data/{main.name}"
        # 1-based breakpoints: last BCR base, first ABL1 base
        rows.append(f"{sample},data/{chim.name},{main_rel},{b},{a + 1}")

    (args.outdir / "samplesheet.csv").write_text("\n".join(rows) + "\n")
    print(f"Demo written to {args.outdir}: reference, {len(CASES)} samples, samplesheet.csv")


if __name__ == "__main__":
    main()
