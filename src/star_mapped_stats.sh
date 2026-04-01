#!/usr/bin/env bash
set -euo pipefail

# Compute per-sample mapping/read stats from STAR Log.final.out files.
# Definitions used here:
# total_mapped_pct =
#   (Uniquely mapped reads %) +
#   (% of reads mapped to multiple loci) +
#   (% of reads mapped to too many loci)
# total_mapped_reads =
#   (Uniquely mapped reads number) +
#   (Number of reads mapped to multiple loci) +
#   (Number of reads mapped to too many loci)
# multimapped_pct =
#   (% of reads mapped to multiple loci) +
#   (% of reads mapped to too many loci)
# multimapped_reads =
#   (Number of reads mapped to multiple loci) +
#   (Number of reads mapped to too many loci)
# unmapped_pct =
#   (% of reads unmapped: too many mismatches) +
#   (% of reads unmapped: too short) +
#   (% of reads unmapped: other)
# unmapped_reads =
#   (Number of reads unmapped: too many mismatches) +
#   (Number of reads unmapped: too short) +
#   (Number of reads unmapped: other)
#
# Usage:
#   ./src/star_mapped_stats.sh [STAR_LOG_DIR]
# Example:
#   ./src/star_mapped_stats.sh data/aligned/star

LOG_DIR="${1:-data/aligned/star}"

if [[ ! -d "${LOG_DIR}" ]]; then
  echo "ERROR: directory not found: ${LOG_DIR}" >&2
  exit 1
fi

# Build a null-delimited file list to safely handle spaces in paths.
mapfile -d '' -t LOGS < <(find "${LOG_DIR}" -maxdepth 1 -type f -name '*.Log.final.out' -print0 | sort -z)

if [[ "${#LOGS[@]}" -eq 0 ]]; then
  echo "ERROR: no STAR final log files found in ${LOG_DIR}" >&2
  exit 1
fi

awk -F'|' '
function trim(s) {
  gsub(/^[[:space:]]+|[[:space:]]+$/, "", s)
  return s
}
BEGIN {
  OFS="\t"
  print "sample", "input_reads", "mapped_reads", "mapped_pct", "multimapped_reads", "multimapped_pct", "unmapped_reads", "unmapped_pct"
}
/Number of input reads/ {
  x=$2
  gsub(/[[:space:]]/, "", x)
  input_reads=x+0
}
/Uniquely mapped reads number/ {
  x=$2
  gsub(/[[:space:]]/, "", x)
  uniq_reads=x+0
}
/Number of reads mapped to multiple loci/ {
  x=$2
  gsub(/[[:space:]]/, "", x)
  multi_reads=x+0
}
/Number of reads mapped to too many loci/ {
  x=$2
  gsub(/[[:space:]]/, "", x)
  too_many_reads=x+0
}
/Number of reads unmapped: too many mismatches/ {
  x=$2
  gsub(/[[:space:]]/, "", x)
  unmap_mm_reads=x+0
}
/Number of reads unmapped: too short/ {
  x=$2
  gsub(/[[:space:]]/, "", x)
  unmap_short_reads=x+0
}
/Number of reads unmapped: other/ {
  x=$2
  gsub(/[[:space:]]/, "", x)
  unmap_other_reads=x+0
}
/Uniquely mapped reads %/ {
  x=$2
  gsub(/[%[:space:]]/, "", x)
  u=x+0
}
/% of reads mapped to multiple loci/ {
  x=$2
  gsub(/[%[:space:]]/, "", x)
  m=x+0
}
/% of reads mapped to too many loci/ {
  x=$2
  gsub(/[%[:space:]]/, "", x)
  t=x+0
}
/% of reads unmapped: too many mismatches/ {
  x=$2
  gsub(/[%[:space:]]/, "", x)
  umm=x+0
}
/% of reads unmapped: too short/ {
  x=$2
  gsub(/[%[:space:]]/, "", x)
  us=x+0
}
/% of reads unmapped: other/ {
  x=$2
  gsub(/[%[:space:]]/, "", x)
  uo=x+0
}
ENDFILE {
  if (u != "" && m != "" && t != "" && umm != "" && us != "" && uo != "" && input_reads != "" && uniq_reads != "" && multi_reads != "" && too_many_reads != "" && unmap_mm_reads != "" && unmap_short_reads != "" && unmap_other_reads != "") {
    total_pct=u+m+t
    total_reads=uniq_reads+multi_reads+too_many_reads
    multimapped_pct=m+t
    multimapped_reads=multi_reads+too_many_reads
    unmapped_pct=umm+us+uo
    unmapped_reads=unmap_mm_reads+unmap_short_reads+unmap_other_reads

    sample=FILENAME
    sub(/^.*\//, "", sample)
    sub(/\.Log\.final\.out$/, "", sample)

    printf "%s\t%.0f\t%.0f\t%.4f\t%.0f\t%.4f\t%.0f\t%.4f\n", sample, input_reads, total_reads, total_pct, multimapped_reads, multimapped_pct, unmapped_reads, unmapped_pct

    n++
    sum_pct += total_pct
    sumsq_pct += total_pct * total_pct
    sum_input += input_reads
    sumsq_input += input_reads * input_reads
    sum_mapped_reads += total_reads
    sumsq_mapped_reads += total_reads * total_reads
    sum_multimapped_pct += multimapped_pct
    sumsq_multimapped_pct += multimapped_pct * multimapped_pct
    sum_multimapped_reads += multimapped_reads
    sumsq_multimapped_reads += multimapped_reads * multimapped_reads
    sum_unmapped_pct += unmapped_pct
    sumsq_unmapped_pct += unmapped_pct * unmapped_pct
    sum_unmapped_reads += unmapped_reads
    sumsq_unmapped_reads += unmapped_reads * unmapped_reads

    if (n == 1 || total_pct < min_pct) {
      min_pct = total_pct
      min_pct_sample = sample
    }
    if (n == 1 || total_pct > max_pct) {
      max_pct = total_pct
      max_pct_sample = sample
    }

    if (n == 1 || input_reads < min_input) {
      min_input = input_reads
      min_input_sample = sample
    }
    if (n == 1 || input_reads > max_input) {
      max_input = input_reads
      max_input_sample = sample
    }

    if (n == 1 || total_reads < min_mapped_reads) {
      min_mapped_reads = total_reads
      min_mapped_reads_sample = sample
    }
    if (n == 1 || total_reads > max_mapped_reads) {
      max_mapped_reads = total_reads
      max_mapped_reads_sample = sample
    }

    if (n == 1 || multimapped_pct < min_multimapped_pct) {
      min_multimapped_pct = multimapped_pct
      min_multimapped_pct_sample = sample
    }
    if (n == 1 || multimapped_pct > max_multimapped_pct) {
      max_multimapped_pct = multimapped_pct
      max_multimapped_pct_sample = sample
    }

    if (n == 1 || multimapped_reads < min_multimapped_reads) {
      min_multimapped_reads = multimapped_reads
      min_multimapped_reads_sample = sample
    }
    if (n == 1 || multimapped_reads > max_multimapped_reads) {
      max_multimapped_reads = multimapped_reads
      max_multimapped_reads_sample = sample
    }

    if (n == 1 || unmapped_pct < min_unmapped_pct) {
      min_unmapped_pct = unmapped_pct
      min_unmapped_pct_sample = sample
    }
    if (n == 1 || unmapped_pct > max_unmapped_pct) {
      max_unmapped_pct = unmapped_pct
      max_unmapped_pct_sample = sample
    }

    if (n == 1 || unmapped_reads < min_unmapped_reads) {
      min_unmapped_reads = unmapped_reads
      min_unmapped_reads_sample = sample
    }
    if (n == 1 || unmapped_reads > max_unmapped_reads) {
      max_unmapped_reads = unmapped_reads
      max_unmapped_reads_sample = sample
    }
  }
  u = m = t = umm = us = uo = ""
  input_reads = uniq_reads = multi_reads = too_many_reads = unmap_mm_reads = unmap_short_reads = unmap_other_reads = ""
}
END {
  if (n == 0) {
    print "ERROR: no parseable STAR stats found" > "/dev/stderr"
    exit 1
  }

  mean_pct = sum_pct / n
  sd_pct = (n > 1) ? sqrt((sumsq_pct - (sum_pct * sum_pct) / n) / (n - 1)) : 0

  mean_input = sum_input / n
  sd_input = (n > 1) ? sqrt((sumsq_input - (sum_input * sum_input) / n) / (n - 1)) : 0

  mean_mapped_reads = sum_mapped_reads / n
  sd_mapped_reads = (n > 1) ? sqrt((sumsq_mapped_reads - (sum_mapped_reads * sum_mapped_reads) / n) / (n - 1)) : 0

  mean_multimapped_pct = sum_multimapped_pct / n
  sd_multimapped_pct = (n > 1) ? sqrt((sumsq_multimapped_pct - (sum_multimapped_pct * sum_multimapped_pct) / n) / (n - 1)) : 0

  mean_multimapped_reads = sum_multimapped_reads / n
  sd_multimapped_reads = (n > 1) ? sqrt((sumsq_multimapped_reads - (sum_multimapped_reads * sum_multimapped_reads) / n) / (n - 1)) : 0

  mean_unmapped_pct = sum_unmapped_pct / n
  sd_unmapped_pct = (n > 1) ? sqrt((sumsq_unmapped_pct - (sum_unmapped_pct * sum_unmapped_pct) / n) / (n - 1)) : 0

  mean_unmapped_reads = sum_unmapped_reads / n
  sd_unmapped_reads = (n > 1) ? sqrt((sumsq_unmapped_reads - (sum_unmapped_reads * sum_unmapped_reads) / n) / (n - 1)) : 0

  printf "\nsummary\n"
  printf "n\t%d\n", n
  printf "mean_mapped_pct\t%.4f\n", mean_pct
  printf "sd_mapped_pct\t%.4f\n", sd_pct
  printf "min_mapped_pct\t%.4f\t%s\n", min_pct, min_pct_sample
  printf "max_mapped_pct\t%.4f\t%s\n", max_pct, max_pct_sample
  printf "range_mapped_pct\t%.4f\t%.4f\n", min_pct, max_pct

  printf "mean_input_reads\t%.2f\n", mean_input
  printf "sd_input_reads\t%.2f\n", sd_input
  printf "min_input_reads\t%.0f\t%s\n", min_input, min_input_sample
  printf "max_input_reads\t%.0f\t%s\n", max_input, max_input_sample
  printf "range_input_reads\t%.0f\t%.0f\n", min_input, max_input

  printf "mean_mapped_reads\t%.2f\n", mean_mapped_reads
  printf "sd_mapped_reads\t%.2f\n", sd_mapped_reads
  printf "min_mapped_reads\t%.0f\t%s\n", min_mapped_reads, min_mapped_reads_sample
  printf "max_mapped_reads\t%.0f\t%s\n", max_mapped_reads, max_mapped_reads_sample
  printf "range_mapped_reads\t%.0f\t%.0f\n", min_mapped_reads, max_mapped_reads

  printf "mean_multimapped_pct\t%.4f\n", mean_multimapped_pct
  printf "sd_multimapped_pct\t%.4f\n", sd_multimapped_pct
  printf "min_multimapped_pct\t%.4f\t%s\n", min_multimapped_pct, min_multimapped_pct_sample
  printf "max_multimapped_pct\t%.4f\t%s\n", max_multimapped_pct, max_multimapped_pct_sample
  printf "range_multimapped_pct\t%.4f\t%.4f\n", min_multimapped_pct, max_multimapped_pct

  printf "mean_multimapped_reads\t%.2f\n", mean_multimapped_reads
  printf "sd_multimapped_reads\t%.2f\n", sd_multimapped_reads
  printf "min_multimapped_reads\t%.0f\t%s\n", min_multimapped_reads, min_multimapped_reads_sample
  printf "max_multimapped_reads\t%.0f\t%s\n", max_multimapped_reads, max_multimapped_reads_sample
  printf "range_multimapped_reads\t%.0f\t%.0f\n", min_multimapped_reads, max_multimapped_reads

  printf "mean_unmapped_pct\t%.4f\n", mean_unmapped_pct
  printf "sd_unmapped_pct\t%.4f\n", sd_unmapped_pct
  printf "min_unmapped_pct\t%.4f\t%s\n", min_unmapped_pct, min_unmapped_pct_sample
  printf "max_unmapped_pct\t%.4f\t%s\n", max_unmapped_pct, max_unmapped_pct_sample
  printf "range_unmapped_pct\t%.4f\t%.4f\n", min_unmapped_pct, max_unmapped_pct

  printf "mean_unmapped_reads\t%.2f\n", mean_unmapped_reads
  printf "sd_unmapped_reads\t%.2f\n", sd_unmapped_reads
  printf "min_unmapped_reads\t%.0f\t%s\n", min_unmapped_reads, min_unmapped_reads_sample
  printf "max_unmapped_reads\t%.0f\t%s\n", max_unmapped_reads, max_unmapped_reads_sample
  printf "range_unmapped_reads\t%.0f\t%.0f\n", min_unmapped_reads, max_unmapped_reads
}
' "${LOGS[@]}"
