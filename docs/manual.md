# RNA-MHscan user manual

RNA-MHscan: an RNA-based pipeline for detecting microhomology at *BCR::ABL1* genomic
breakpoints from total-RNA hybridization-capture sequencing.

1. [Installation](#installation)
2. [Input](#input)
3. [Running](#running)
4. [Parameters](#parameters)
5. [Output](#output)
6. [Troubleshooting](#troubleshooting)

## Installation

**conda (recommended).**

```bash
git clone https://github.com/sapath-dbi/RNA-MHscan.git && cd RNA-MHscan
conda env create -f environment.yml
conda activate rna-mhscan
rna-mhscan --version
pytest            # optional: unit tests + end-to-end demo
```

Tested with Python 3.11–3.13, pysam 0.24, samtools 1.21–1.25 and BWA 0.7.12–0.7.19 (the manuscript used BWA 0.7.12).

**Docker.**

```bash
docker build -t rna-mhscan .
docker run --rm -v "$PWD":/work -w /work rna-mhscan run -s samples.csv -r ref.fa -o out
```

**IGV snapshots (optional).** Install IGV (2.16 or later). On a server without a
display, also install `xvfb` and pass `--igv --igv-cmd "xvfb-run -a igv.sh"`.

## Input

**1. Samplesheet (CSV).** One row per sample. Relative paths are read relative to the
samplesheet's folder.

| column | required | example | notes |
| --- | --- | --- | --- |
| `sample_id` | yes | CML_0001 | unique; used for all output names |
| `chimeric_alignment` | yes | data/CML_0001.Chimeric.cram | STAR chimeric output (Chimeric.out), BAM or CRAM |
| `main_alignment` | no | data/CML_0001.Aligned.cram | STAR main output; empty = chimeric-only mode |
| `bcr_breakpoint` | yes | 23632600 | 1-based position on the BCR chromosome |
| `abl1_breakpoint` | yes | 133729451 | 1-based position on the ABL1 chromosome |

**2. Alignments.** BAM or CRAM, preferably indexed (an index is built in the output
folder if missing). Supplementary segments in the chimeric file should be
soft-clipped: hard-clipped segments carry no `S` in the CIGAR and are not selected
as candidates.

**3. Reference.** The FASTA used to create the alignments (needed to decode CRAM and
for re-alignment), indexed once:

```bash
samtools faidx human_g1k_v37_decoy.fasta
bwa index human_g1k_v37_decoy.fasta     # about 1 hour, about 5 GB RAM
```

Breakpoints, chromosome names and the reference must use the same build and naming
(`22`/`9` for b37; `chr22`/`chr9` for hg19 → `--chrom-bcr chr22 --chrom-abl1 chr9`).

**4. Inversions (optional).** CSV with `sample_id` and `inversion_read_count` for
samples with a BCR::ABL1 or ABL1::BCR inversion detected by a separate method. Only
annotates the output.

## Running

`rna-mhscan run` executes every step. Each step can also run alone, so a run can be
resumed from the middle (all steps take the same options; a step reads the previous
step's files from `--outdir`).

| command | step | main output in `--outdir` |
| --- | --- | --- |
| `qc` | integrity check of all alignment files | `qc/qc_report.tsv` |
| `extract` | candidate reads from chimeric + main files (±5 bp); soft-clip ≥10 bp, no N | `samples/<id>/extract/<id>_junction_candidates.bam` |
| `remap` | BWA-MEM re-alignment | `samples/<id>/remap/<id>.remapped.bam` |
| `call` | classification, window filter, consensus, microhomology, cross-validation | `samples/<id>/calls/` and the result table |
| `annotate` | result table only (e.g. after changing `--mmej-min`) | `rna-mhscan_results.tsv` |
| `igv` | IGV batch files, snapshots with `--igv` | `igv/` |

```bash
# everything
rna-mhscan run -s samples.csv -r ref.fa -o out -t 8

# same, with a config file (any option; command line overrides it)
rna-mhscan run --config config/config.example.yaml

# rerun only the table with a different threshold
rna-mhscan annotate -s samples.csv -o out --mmej-min 2
```

A sample whose chimeric file fails QC is skipped (`status = qc_failed`). If only the
main file fails, the sample is analysed in chimeric-only mode. One failing sample
never stops the batch; its error is in `rna-mhscan.log` and in the `status` column.

## Parameters

Defaults are the values used in the manuscript.

| option | default | meaning |
| --- | --- | --- |
| `--threads`, `-t` | 8 | threads for BWA and samtools |
| `--chrom-bcr` / `--chrom-abl1` | 22 / 9 | chromosome names in the reference |
| `--deep-qc` | off | decode every record during QC (slow) |
| `--chimeric-stats` | off | report supplementary / SA-tag / cross-chromosome mate % in QC |
| `--extract-window` | 5 | bp around each breakpoint used to pull reads |
| `--min-softclip` | 10 | minimum length of the longest soft-clip to keep a read |
| `--bwa-args` | `-Y -T 0 -B 6 -O 5 -E 2 -L 2,2 -K 15` | BWA-MEM settings |
| `--bp-window` | 30 | read kept if breakpoint ± this window overlaps the read span |
| `--read-length` | 146 | read span used by the window filter |
| `--anchor-nt` | 5 | breakpoint-proximal bases used to bucket reads before clustering |
| `--min-overlap` | 10 | overlap needed to join a read to a cluster |
| `--mmej-min` | 3 | microhomology length called MMEJ+ (≥2 bp is also reported) |
| `--inversions` | none | optional inversion table |
| `--igv` / `--igv-cmd` / `--igv-window` | off / `igv.sh` / 1 | IGV snapshots |
| `--no-keep-intermediate` | keep | delete intermediate BAM/SAM/FASTQ files |

## Output

```
out/
├── rna-mhscan_results.tsv        one row per sample (columns: output_columns.md)
├── rna-mhscan.log                full log
├── qc/qc_report.tsv            per-file QC result
├── igv/                        batch files and PNGs
└── samples/<id>/
    ├── status.txt
    ├── extract/                candidate names per source, merged and filtered BAM
    ├── remap/                  FASTQ, BWA SAM, <id>.remapped.bam (+ .bai)
    └── calls/                  <id>_bcr.bam, <id>_abl.bam, *_matched_seq.txt,
                                *_softclip_seq.txt, <id>.call.json
```

`*_matched_seq.txt` (read name, aligned sequence) and `*_softclip_seq.txt` (read name,
CIGAR, soft-clipped sequence) have the same content as the original scripts' files,
so any call can be traced back to its reads.

## Troubleshooting

See [faq.md](faq.md).
