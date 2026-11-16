# Demo

The demo is a small, made-up dataset for checking that RNA-MHscan is installed and gives the
right answer. It runs in about 10 seconds and needs no patient data.

## What is in it

Three samples, each with one *BCR::ABL1* fusion junction. The junctions were built so the
correct call is known in advance:

| sample | BCR side \| ABL1 side of the fusion | what it tests | expected |
| --- | --- | --- | --- |
| DEMO1_MMEJpos_GAGTG | `…GGCCGCTGTG GAGTG \| GGTTTTTATC…` | true microhomology: GAGTG exists in both *BCR* and *ABL1*, and one copy is kept (the K562 junction) | MMEJ⁺, `GAGTG`, 5 bp |
| DEMO2_tandem_AGG | `…AAGTTTCTCG AGG \| AGG CTGAATAATA…` | two adjacent copies: *BCR* ends with AGG and *ABL1* starts with AGG, and both are kept. This looks like 3 bp microhomology but is not | MMEJ⁻, `tandem_dup_flag = yes` |
| DEMO3_blunt | `…GTCAGGTCC \| GATTTACAGT…` | nothing shared | MMEJ⁻, 0 bp |

DEMO1 and DEMO2 use the junction sequences of the K562 cell line and of "Sample 2" in the
manuscript's supplementary figures. The surrounding sequence is random.

| file | what it is |
| --- | --- |
| `ref/demo_ref.fa` | a small reference with two 30 kb contigs named `22` (BCR side) and `9` (ABL1 side). It is not the human genome; it keeps the demo small |
| `data/<sample>.Chimeric.bam` | 30 read pairs (146 bp) across the junction, standing in for STAR `Chimeric.out` |
| `data/<sample>.Aligned.bam` | 60 normal read pairs around both breakpoints, standing in for STAR `Aligned.out`. Eight of them have a short 8 bp soft-clip that the pipeline should discard. DEMO3 has no file here, to test the chimeric-only mode |
| `samplesheet.csv` | the input table: file paths and the BCR and ABL1 breakpoints |
| `expected_output/rna-mhscan_results.tsv` | the correct result |

## Run it

```bash
rna-mhscan run --samplesheet demo/samplesheet.csv \
               --reference demo/ref/demo_ref.fa \
               --outdir demo_out

diff demo_out/rna-mhscan_results.tsv demo/expected_output/rna-mhscan_results.tsv
```

No output from `diff` means your installation gives the expected answer.

## What to look at afterwards

| path | contents |
| --- | --- |
| `demo_out/rna-mhscan_results.tsv` | one row per sample: `mmej_call`, `mh_seq`, `mh_length`, `tandem_dup_flag`, supporting reads |
| `demo_out/samples/<sample>/calls/` | the BCR-side and ABL1-side junction reads and sequences used for the call |
| `demo_out/samples/<sample>/remap/<sample>.remapped.bam` | BWA-MEM re-aligned reads; open in IGV with `demo/ref/demo_ref.fa` |
| `demo_out/igv/<sample>_igv_batch.txt` | IGV batch file; `--igv` takes the screenshots automatically |

## Rebuild the data

`python demo/simulate_junctions.py` writes the reference, BAM files and samplesheet again
(needs `bwa` and `samtools`).
