# Output columns (`rna-mhscan_results.tsv`)

Tab-separated, header on line 1, one row per samplesheet sample.

| column | meaning |
| --- | --- |
| `sample_id` | sample identifier from the samplesheet |
| `status` | `ok`, `qc_failed`, `no_candidate_reads`, `no_remapped_reads`, `error_<step>` |
| `mmej_call` | `MMEJ+` (≥ `--mmej-min` bp, one copy at the junction), `MMEJ-` (shorter, or two adjacent copies), `no_call` (no junction reads on one or both sides, or the sample did not finish) |
| `mh_seq` | longest sequence that is a suffix of the BCR consensus and a prefix of the ABL1 consensus |
| `mh_length` | its length (bp) |
| `mh_ge2` | `yes` if length ≥2 bp and `tandem_dup_flag = no` |
| `mh_ge3` | `yes` if length ≥ `--mmej-min` (3) bp and `tandem_dup_flag = no` |
| `tandem_dup_flag` | `yes` if the fusion keeps two adjacent copies of `mh_seq` (soft-clip comparison returned the same sequence on both sides and it equals `mh_seq`); called MMEJ- |
| `softclip_shared_seq` | sequence returned by both soft-clip comparisons (empty if they differ) |
| `softclip_shared_length` | its length (bp) |
| `bcr_adjacent_repeat` | BCR consensus ends with two copies of `mh_seq` |
| `abl1_adjacent_repeat` | ABL1 consensus begins with two copies of `mh_seq` |
| `adjacent_repeat` | either of the two |
| `bcr_support_reads` | reads in the largest BCR-side cluster |
| `abl1_support_reads` | reads in the largest ABL1-side cluster |
| `min_support_reads` | the smaller of the two |
| `bcr_breakpoint`, `abl1_breakpoint` | breakpoints from the samplesheet |
| `bcr_consensus`, `abl1_consensus` | consensus sequences used for the call |
| `inversion_status` | `inversion` / `no` (only with `--inversions`) |
| `inversion_support_reads` | inversion-supporting reads (only with `--inversions`) |
