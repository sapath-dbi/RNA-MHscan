# FAQ and troubleshooting

| message or symptom | likely cause | fix |
| --- | --- | --- |
| `status = qc_failed` | chimeric CRAM/BAM truncated or corrupt | re-transfer or regenerate the file; check `qc/qc_report.tsv` |
| `status = no_candidate_reads` | breakpoints wrong, chromosome naming differs, or no soft-clipped reads at the junction | check the samplesheet; use `--chrom-bcr chr22 --chrom-abl1 chr9` for UCSC references |
| `chromosome '22' not in ...` | reference uses `chr22` | `--chrom-bcr chr22 --chrom-abl1 chr9` |
| `is a CRAM file; --reference is required` | CRAM needs its reference to decode | pass `--reference` (the FASTA used to write the CRAM) |
| CRAM decode error / MD5 mismatch | a different reference from the one used for the CRAM | use the original reference |
| `BWA index not found` | reference not indexed | `bwa index reference.fa` |
| `mmej_call = no_call` with `status = ok` | no junction reads on one side after the window filter | check the breakpoint coordinates; inspect `samples/<id>/calls/` |
| many candidates lost | supplementary segments in the chimeric file are hard-clipped | write chimeric output with soft clips (STAR `--chimOutType WithinBAM SoftClip`, or `SeparateSAMold`) |
| blank IGV images | no display | `--igv-cmd "xvfb-run -a igv.sh"`, or skip `--igv` and open the batch files later |

**Why is a sample with a 3 bp `mh_seq` called MMEJ-?** Check `tandem_dup_flag`. If it is
`yes`, the fusion keeps two adjacent copies of the motif (e.g. `AGG|AGG`), one from *BCR*
and one from *ABL1*. MMEJ repair keeps a single copy, so the junction is MMEJ-. See
[method.md](method.md#6-soft-clip-cross-validation).

**Can I use DNA (WGS/WES) data?** The method only needs soft-clipped reads at the
junction and an SA tag after re-alignment, so BWA-aligned DNA should work by passing
the BAM as `chimeric_alignment`. This has not been validated.

**Can I change the MMEJ threshold?** `rna-mhscan annotate ... --mmej-min 2` rewrites the
table without rerunning the other steps.
