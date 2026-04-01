#!/bin/bash
set -euo pipefail

SAMPLE_LIST="sra.txt"

if [[ ! -s "${SAMPLE_LIST}" ]]; then
  echo "ERROR: ${SAMPLE_LIST} not found or empty"
  exit 1
fi

N=$(wc -l < "${SAMPLE_LIST}")
LAST=$((N - 1))

echo "Submitting STAR array for ${N} samples (0-${LAST})"
sbatch --array=0-"${LAST}" run_star_align.sh
