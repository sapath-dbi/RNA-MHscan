#!/usr/bin/env bash
#
# check_alignments.sh - check the integrity of every CRAM/BAM file in a folder
# and list the files with problems. Standalone helper; `rna-mhscan qc` runs the
# same checks for the files in a samplesheet.
#
# Core check: `samtools quickcheck` (truncated file, missing EOF block, corrupt
# header). Optional: full decode, index presence, chimeric-read statistics.
#
set -uo pipefail

usage() {
  cat <<'EOF'
Usage: check_alignments.sh <folder> [options]

Check every .cram / .bam file in <folder> and list the files with problems.

Options:
  -r            search sub-folders recursively
  -d            deep check: decode every record with samtools view
                (slow, but finds internal block corruption quickcheck misses)
  -i            also check that each file has an index (.crai / .bai)
  -c            chimeric statistics: % supplementary records (FLAG 0x800),
                % records with an SA:Z tag, % pairs on different chromosomes.
                Files whose supplementary % exceeds the threshold are flagged.
  --chim-thresh PCT  supplementary % threshold for -c (default 5.0)
  --pattern GLOB     only check files matching this pattern
                     (default: both '*.cram' and '*.bam')
  --chim-suffix SFX  file-name suffix of chimeric CRAMs (default '.Chimeric.cram');
                     chimeric and main files are counted and reported separately
  --chim-suffix-bam SFX  file-name suffix of chimeric BAMs (default '.Chimeric.bam')
  --chimeric-only    only check files ending in .Chimeric.cram or .Chimeric.bam
  --ref FILE    reference FASTA (needed to decode CRAM for -d / -c; not for BAM)
  -j N          files checked in parallel (default 1)
  -h            show this help

Examples:
  check_alignments.sh /data/aligned                  # both *.cram and *.bam
  check_alignments.sh /data/aligned -r -i
  # quickcheck chimeric files only
  check_alignments.sh /data/aligned -r --chimeric-only
  # BAM only
  check_alignments.sh /data/aligned -r --pattern '*.bam'
  check_alignments.sh /data/crams -c --chim-thresh 10 --ref /ref/GRCh38.fa
  check_alignments.sh /data/crams -d --ref /ref/GRCh38.fa
EOF
}

# ---------- arguments ----------
DIR=""
RECURSIVE=0
DEEP=0
CHECK_INDEX=0
CHIMERIC=0
CHIM_THRESH=5.0
PATTERN='*.cram'
PATTERN2='*.bam'              # cleared when --pattern is given
CHIM_SUFFIX='.Chimeric.cram'
CHIM_SUFFIX_BAM='.Chimeric.bam'
REF=""
JOBS=1

while [[ $# -gt 0 ]]; do
  case "$1" in
    -r) RECURSIVE=1; shift ;;
    -d) DEEP=1; shift ;;
    -i) CHECK_INDEX=1; shift ;;
    -c) CHIMERIC=1; shift ;;
    --chim-thresh) CHIM_THRESH="$2"; shift 2 ;;
    --chim-suffix) CHIM_SUFFIX="$2"; shift 2 ;;
    --chim-suffix-bam) CHIM_SUFFIX_BAM="$2"; shift 2 ;;
    --pattern) PATTERN="$2"; PATTERN2=""; shift 2 ;;
    --chimeric-only) PATTERN='*.Chimeric.cram'; PATTERN2='*.Chimeric.bam'; shift ;;
    --ref) REF="$2"; shift 2 ;;
    -j) JOBS="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    -*) echo "Unknown option: $1" >&2; usage; exit 1 ;;
    *) DIR="$1"; shift ;;
  esac
done

if [[ -z "$DIR" ]]; then
  echo "Error: a folder is required" >&2
  usage
  exit 1
fi
if [[ ! -d "$DIR" ]]; then
  echo "Error: folder not found: $DIR" >&2
  exit 1
fi
if ! command -v samtools >/dev/null 2>&1; then
  echo "Error: samtools not found; activate the conda environment" >&2
  exit 1
fi
if [[ -n "$REF" && ! -f "$REF" ]]; then
  echo "Error: reference not found: $REF" >&2
  exit 1
fi

# ---------- is this a chimeric file (CRAM or BAM)? ----------
is_chim() {
  case "$1" in
    *"$CHIM_SUFFIX"|*"$CHIM_SUFFIX_BAM") return 0 ;;
    *) return 1 ;;
  esac
}
export -f is_chim
export CHIM_SUFFIX CHIM_SUFFIX_BAM

# ---------- find CRAM/BAM files ----------
mapfile -d '' CRAMS < <(
  if [[ -n "$PATTERN2" ]]; then
    if [[ $RECURSIVE -eq 1 ]]; then
      find "$DIR" -type f \( -name "$PATTERN" -o -name "$PATTERN2" \) -print0
    else
      find "$DIR" -maxdepth 1 -type f \( -name "$PATTERN" -o -name "$PATTERN2" \) -print0
    fi
  else
    if [[ $RECURSIVE -eq 1 ]]; then
      find "$DIR" -type f -name "$PATTERN" -print0
    else
      find "$DIR" -maxdepth 1 -type f -name "$PATTERN" -print0
    fi
  fi
)

TOTAL=${#CRAMS[@]}
if [[ $TOTAL -eq 0 ]]; then
  if [[ -n "$PATTERN2" ]]; then
    echo "No files matching \"$PATTERN\" or \"$PATTERN2\" in $DIR"
  else
    echo "No files matching \"$PATTERN\" in $DIR"
  fi
  exit 0
fi

if [[ -n "$PATTERN2" ]]; then
  echo "Found $TOTAL files (pattern: $PATTERN, $PATTERN2); checking..." >&2
else
  echo "Found $TOTAL files (pattern: $PATTERN); checking..." >&2
fi

# count chimeric vs main files
N_CHIM=0
N_REG=0
for f in "${CRAMS[@]}"; do
  if is_chim "$f"; then
    N_CHIM=$((N_CHIM+1))
  else
    N_REG=$((N_REG+1))
  fi
done
echo "  main: $N_REG, chimeric ($CHIM_SUFFIX / $CHIM_SUFFIX_BAM): $N_CHIM" >&2

STAT_ROWS=()

# ---------- check one file ----------
check_one() {
  local f="$1"
  local reasons=()

  # 1) quickcheck: truncation / EOF / header
  if ! samtools quickcheck "$f" 2>/dev/null; then
    reasons+=("quickcheck failed (truncated / missing EOF / corrupt header)")
  fi

  # 2) index (.crai for CRAM, .bai for BAM)
  if [[ $CHECK_INDEX -eq 1 ]]; then
    if [[ ! -f "${f}.crai" && ! -f "${f%.cram}.crai" \
       && ! -f "${f}.bai"  && ! -f "${f%.bam}.bai" ]]; then
      reasons+=("index missing (.crai/.bai)")
    fi
  fi

  # 3) deep check: decode every record
  if [[ $DEEP -eq 1 ]]; then
    local view_err
    if [[ -n "$REF" ]]; then
      view_err=$(samtools view -T "$REF" "$f" > /dev/null 2>&1; echo $?)
    else
      view_err=$(samtools view "$f" > /dev/null 2>&1; echo $?)
    fi
    if [[ "$view_err" != "0" ]]; then
      reasons+=("full decode failed (corrupt block or wrong reference)")
    fi
  fi

  # 4) chimeric statistics in one pass: supplementary / SA tag / cross-chromosome pairs
  if [[ $CHIMERIC -eq 1 ]]; then
    local awk_prog='
{
  total++
  if (int($2/2048)%2==1) supp++
  if ($7!="=" && $7!="*" && $7!=$3) diffchr++
  if ($0 ~ /\tSA:Z:/) sa++
}
END {
  if (total==0) { print "0 0 0.000 0 0.000 0 0.000"; exit }
  printf "%d %d %.3f %d %.3f %d %.3f\n", \
    total, supp, supp/total*100, diffchr, diffchr/total*100, sa, sa/total*100
}'
    local stats
    if [[ -n "$REF" ]]; then
      stats=$(samtools view -T "$REF" "$f" 2>/dev/null | awk "$awk_prog")
    else
      stats=$(samtools view "$f" 2>/dev/null | awk "$awk_prog")
    fi
    local c_total c_supp c_supp_pct c_diffchr c_diffchr_pct c_sa c_sa_pct
    read -r c_total c_supp c_supp_pct c_diffchr c_diffchr_pct c_sa c_sa_pct <<< "$stats"
    c_total=${c_total:-0}; c_supp=${c_supp:-0}; c_supp_pct=${c_supp_pct:-0.000}
    c_diffchr=${c_diffchr:-0}; c_diffchr_pct=${c_diffchr_pct:-0.000}
    c_sa=${c_sa:-0}; c_sa_pct=${c_sa_pct:-0.000}

    echo "STAT|$f|$c_total|$c_supp|$c_supp_pct|$c_diffchr|$c_diffchr_pct|$c_sa|$c_sa_pct"

    # flag when the supplementary % reaches the threshold
    if awk "BEGIN{exit !($c_supp_pct >= $CHIM_THRESH)}"; then
      reasons+=("high chimeric fraction: supplementary ${c_supp_pct}% (threshold ${CHIM_THRESH}%)")
    fi
  fi

  if [[ ${#reasons[@]} -gt 0 ]]; then
    local joined
    joined=$(IFS='; '; echo "${reasons[*]}")
    echo "BAD|$f|$joined"
  fi
}
export -f check_one
export DEEP CHECK_INDEX REF CHIMERIC CHIM_THRESH

# ---------- run ----------
# files are checked in parallel with -j
RESULTS=$(
  printf '%s\0' "${CRAMS[@]}" \
    | xargs -0 -P "$JOBS" -I {} bash -c 'check_one "$@"' _ {}
)

BAD_REG_FILES=();  BAD_REG_REASONS=()
BAD_CHIM_FILES=(); BAD_CHIM_REASONS=()

if [[ -n "$RESULTS" ]]; then
  while IFS='|' read -r tag rest; do
    case "$tag" in
      BAD)
        IFS='|' read -r file reason <<< "$rest"
        if is_chim "$file"; then
          BAD_CHIM_FILES+=("$file"); BAD_CHIM_REASONS+=("$reason")
        else
          BAD_REG_FILES+=("$file");  BAD_REG_REASONS+=("$reason")
        fi
        ;;
      STAT)
        STAT_ROWS+=("$rest")
        ;;
    esac
  done <<< "$RESULTS"
fi

# ---------- chimeric statistics table ----------
if [[ $CHIMERIC -eq 1 && ${#STAT_ROWS[@]} -gt 0 ]]; then
  echo "------------------------------------------------" >&2
  echo "Chimeric statistics (supp = supplementary, diffchr = mates on different chromosomes, sa = SA tag):" >&2
  printf "%-32s %10s %8s %9s %9s\n" "file" "total" "supp%" "diffchr%" "sa%" >&2
  for row in "${STAT_ROWS[@]}"; do
    IFS='|' read -r f total supp supp_pct diffchr diffchr_pct sa sa_pct <<< "$row"
    printf "%-32s %10s %7s%% %8s%% %8s%%\n" \
      "$(basename "$f")" "$total" "$supp_pct" "$diffchr_pct" "$sa_pct" >&2
  done
fi

# ---------- summary ----------
NBAD_REG=${#BAD_REG_FILES[@]}
NBAD_CHIM=${#BAD_CHIM_FILES[@]}
NBAD=$((NBAD_REG + NBAD_CHIM))

echo "================================================" >&2
echo "Summary:" >&2
echo "  main files:     $N_REG checked, $NBAD_REG with problems" >&2
echo "  chimeric files: $N_CHIM checked, $NBAD_CHIM with problems" >&2
echo "================================================" >&2

# ---- main-file problems ----
echo "" >&2
echo ">>> main files with problems ($NBAD_REG):" >&2
if [[ $NBAD_REG -eq 0 ]]; then
  echo "    (none)" >&2
else
  for i in "${!BAD_REG_FILES[@]}"; do
    echo "    [problem] ${BAD_REG_FILES[$i]}" >&2
    echo "              reason: ${BAD_REG_REASONS[$i]}" >&2
  done
fi

# ---- chimeric-file problems ----
echo "" >&2
echo ">>> chimeric files with problems ($NBAD_CHIM):" >&2
if [[ $NBAD_CHIM -eq 0 ]]; then
  echo "    (none)" >&2
else
  for i in "${!BAD_CHIM_FILES[@]}"; do
    echo "    [problem] ${BAD_CHIM_FILES[$i]}" >&2
    echo "              reason: ${BAD_CHIM_REASONS[$i]}" >&2
  done
fi

# ---- write the two lists ----
if [[ $NBAD_REG -gt 0 ]]; then
  printf '%s\n' "${BAD_REG_FILES[@]}" > bad_cram_list.txt
  echo "" >&2
  echo "main files with problems: $(realpath bad_cram_list.txt)" >&2
fi
if [[ $NBAD_CHIM -gt 0 ]]; then
  printf '%s\n' "${BAD_CHIM_FILES[@]}" > bad_chimeric_list.txt
  echo "chimeric files with problems: $(realpath bad_chimeric_list.txt)" >&2
fi

if [[ $NBAD -gt 0 ]]; then
  exit 2
fi

exit 0