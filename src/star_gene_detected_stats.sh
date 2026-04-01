#!/usr/bin/env bash
set -euo pipefail

# Compute per-sample number of detected genes from STAR ReadsPerGene.out.tab files.
#
# STAR columns:
#   col1 = gene_id / summary label
#   col2 = unstranded counts
#   col3 = stranded counts (read1 sense)
#   col4 = stranded counts (read2 sense)
#
# Detected gene definition here:
#   count > 0 for a gene row (non-summary row).
#   Summary rows start with "N_" and are excluded.
#
# Usage:
#   ./src/star_gene_detected_stats.sh [STAR_DIR] [COUNT_COLUMN]
#
# Examples:
#   ./src/star_gene_detected_stats.sh
#   ./src/star_gene_detected_stats.sh data/aligned/star 2
#   ./src/star_gene_detected_stats.sh data/aligned/star 3

STAR_DIR="${1:-data/aligned/star}"
COUNT_COL="${2:-2}"

if [[ ! -d "${STAR_DIR}" ]]; then
  echo "ERROR: directory not found: ${STAR_DIR}" >&2
  exit 1
fi

if [[ "${COUNT_COL}" != "2" && "${COUNT_COL}" != "3" && "${COUNT_COL}" != "4" ]]; then
  echo "ERROR: COUNT_COLUMN must be 2, 3, or 4 (got: ${COUNT_COL})" >&2
  exit 1
fi

mapfile -d '' -t FILES < <(find "${STAR_DIR}" -maxdepth 1 -type f -name '*.ReadsPerGene.out.tab' -print0 | sort -z)

if [[ "${#FILES[@]}" -eq 0 ]]; then
  echo "ERROR: no STAR ReadsPerGene.out.tab files found in ${STAR_DIR}" >&2
  exit 1
fi

awk -v c="${COUNT_COL}" '
BEGIN {
  OFS="\t"
  print "sample", "genes_detected"
}
FNR == 1 {
  detected = 0
}
$1 !~ /^N_/ {
  if ($(c) + 0 > 0) {
    detected++
  }
}
ENDFILE {
  sample = FILENAME
  sub(/^.*\//, "", sample)
  sub(/\.ReadsPerGene\.out\.tab$/, "", sample)

  printf "%s\t%d\n", sample, detected

  n++
  sum += detected
  sumsq += detected * detected

  if (n == 1 || detected < minv) {
    minv = detected
    min_sample = sample
  }
  if (n == 1 || detected > maxv) {
    maxv = detected
    max_sample = sample
  }
}
END {
  if (n == 0) {
    print "ERROR: no parseable gene count files found" > "/dev/stderr"
    exit 1
  }

  mean = sum / n
  sd = (n > 1) ? sqrt((sumsq - (sum * sum) / n) / (n - 1)) : 0

  printf "\nsummary\n"
  printf "count_column\t%d\n", c
  printf "n\t%d\n", n
  printf "mean_genes_detected\t%.2f\n", mean
  printf "sd_genes_detected\t%.2f\n", sd
  printf "min_genes_detected\t%d\t%s\n", minv, min_sample
  printf "max_genes_detected\t%d\t%s\n", maxv, max_sample
  printf "range_genes_detected\t%d\t%d\n", minv, maxv
}
' "${FILES[@]}"
