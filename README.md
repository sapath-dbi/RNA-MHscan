# RNA-MHscan

**An RNA-based pipeline for detecting microhomology at *BCR::ABL1* genomic breakpoints from
total-RNA hybridization-capture sequencing.**

[![tests](https://github.com/sapath-dbi/RNA-MHscan/actions/workflows/tests.yml/badge.svg)](https://github.com/sapath-dbi/RNA-MHscan/actions)
![version](https://img.shields.io/badge/version-1.0.0-blue)
![license](https://img.shields.io/badge/license-MIT-green)
<!-- DOI badge: add after the first Zenodo release -->

Total-RNA capture sequencing retains pre-spliced transcripts, so reads spanning the genomic
*BCR::ABL1* junction are present in RNA data. Given STAR alignments and curated BCR and ABL1
breakpoint coordinates, RNA-MHscan reconstructs the sequence on each side of the junction,
reports the microhomology shared by *BCR* and *ABL1*, and classifies each sample as
**MMEJ⁺** (≥3 bp microhomology, one copy retained at the junction) or **MMEJ⁻**.

![RNA-MHscan workflow](docs/images/workflow.png)

## Workflow

1. **QC** – every CRAM/BAM is checked with `samtools quickcheck` (truncation, missing EOF block, invalid header).
2. **Candidate junction reads** – soft-clipped reads at the BCR and ABL1 breakpoints (±5 bp) are taken from the STAR chimeric and main alignments with all their mates and split segments; reads are kept if their longest soft-clip is ≥10 bp and they are not spliced (no `N`).
3. **BWA-MEM re-alignment** – reads are re-aligned (`-Y -T 0 -B 6 -O 5 -E 2 -L 2,2 -K 15`) so each split read is clipped exactly at the junction. This removes ambiguous STAR chimeric placements that can create false microhomology.
4. **Junction reads and consensus** – BCR-side (aligned → clipped) and ABL1-side (clipped → aligned) reads with a supplementary alignment on the fusion partner are clustered, and a consensus is built for each side.
5. **Microhomology** – the longest sequence that ends the BCR consensus and starts the ABL1 consensus.
6. **Cross-check and classification** – candidates are compared with the soft-clipped sequence; a junction that keeps *two* adjacent copies of the motif (e.g. `AGG|AGG`) is MMEJ⁻.

Output: one results table per run, plus IGV batch files and optional IGV screenshots of the
BCR and ABL1 breakpoints for every sample.

<!-- Optional: insert Supplementary Figure SR2 here as docs/images/example_mmej_classification.svg
![MMEJ+ and MMEJ- examples](docs/images/example_mmej_classification.svg) -->

## Installation

```bash
git clone https://github.com/sapath-dbi/RNA-MHscan.git
cd RNA-MHscan
conda env create -f environment.yml      # Python, pysam, samtools, BWA
conda activate rna-mhscan
rna-mhscan --version
```

Docker: `docker build -t rna-mhscan .`, then
`docker run --rm -v "$PWD":/work -w /work rna-mhscan run -s samples.csv -r ref.fa -o out`.

## Quick start: run the demo (about 10 seconds)

```bash
rna-mhscan run --samplesheet demo/samplesheet.csv \
               --reference demo/ref/demo_ref.fa \
               --outdir demo_out
```

The demo has three small samples with a known answer:

| sample | junction (BCR \| ABL1) | expected |
| --- | --- | --- |
| DEMO1_MMEJpos_GAGTG | `…GCTGTG GAGTG GGTTTT…` (K562-like, one copy of GAGTG) | MMEJ⁺, 5 bp |
| DEMO2_tandem_AGG | `…TCTCG AGG AGG CTGAAT…` (both copies of AGG kept) | MMEJ⁻ |
| DEMO3_blunt | `…GGTCC GATTTA…` (nothing shared) | MMEJ⁻, 0 bp |

Check the result: `diff demo_out/rna-mhscan_results.tsv demo/expected_output/rna-mhscan_results.tsv`
(no output means it matches). [demo/README.md](demo/README.md) explains the demo step by step.

## Input

| what | details |
| --- | --- |
| samplesheet (CSV) | `sample_id`, `chimeric_alignment`, `main_alignment` (optional), `bcr_breakpoint`, `abl1_breakpoint` (1-based) |
| alignments | STAR `Chimeric.out` and `Aligned.out` as BAM or CRAM |
| reference | FASTA used for alignment (GRCh37 b37 decoy in the manuscript), with `.fai` and BWA index |

## Output

`rna-mhscan_results.tsv`, one row per sample. Main columns:

| column | meaning |
| --- | --- |
| `mmej_call` | MMEJ+, MMEJ- or no_call |
| `mh_seq`, `mh_length` | microhomology sequence and length (bp) |
| `tandem_dup_flag` | `yes` when both copies of the motif are kept at the junction |
| `bcr_support_reads`, `abl1_support_reads`, `min_support_reads` | reads behind each side's consensus |

All columns: [docs/output_columns.md](docs/output_columns.md). IGV files are in `igv/`.

## Key parameters

| option | default | meaning |
| --- | --- | --- |
| `--chrom-bcr`, `--chrom-abl1` | 22, 9 | chromosome names (`chr22`/`chr9` for UCSC references) |
| `--extract-window` | 5 | bp around each breakpoint used to pull candidate reads |
| `--min-softclip` | 10 | minimum longest soft-clip of a candidate read |
| `--bwa-args` | `-Y -T 0 -B 6 -O 5 -E 2 -L 2,2 -K 15` | re-alignment settings |
| `--mmej-min` | 3 | microhomology length called MMEJ⁺ |
| `--igv` | off | take IGV screenshots (needs IGV) |

Full reference: [docs/manual.md](docs/manual.md). Method details: [docs/method.md](docs/method.md).

## Limitations

- Breakpoints must be supplied; RNA-MHscan does not detect them.
- Developed on GRCh37 total-RNA capture data aligned with STAR; other data types are untested.
- *BCR::ABL1* or *ABL1::BCR* inversions are only annotated (`--inversions`), not resolved.
- Long tandem repeats spanning the junction remain ambiguous; review these in IGV.

## Citation

Jiang Y, et al. [manuscript title]. [journal, year]. DOI: [ ]

## Licence

MIT (see [LICENSE](LICENSE)). Questions and bug reports: GitHub issue tracker.
