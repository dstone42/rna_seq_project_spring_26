#!/bin/bash
#SBATCH --job-name=multiqc_star
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --partition=kingspeak
#SBATCH --account=bmi6021
#SBATCH --qos=kingspeak
#SBATCH --output=data/log/multiqc_star_%j.out
#SBATCH --error=data/log/multiqc_star_%j.err

set -euo pipefail

# Usage:
#   sbatch src/run_multiqc_star.sh [STAR_DIR] [OUT_DIR]
#   bash src/run_multiqc_star.sh [STAR_DIR] [OUT_DIR]
#
# Defaults:
#   STAR_DIR = data/aligned/star
#   OUT_DIR  = data/stats/multiqc/star

STAR_DIR="${1:-data/aligned/star}"
OUT_DIR="${2:-data/stats/multiqc/star}"
REPORT_NAME="multiqc_star"
REPORT_TITLE="RNA-seq STAR alignment MultiQC"

if [[ ! -d "${STAR_DIR}" ]]; then
  echo "ERROR: STAR directory not found: ${STAR_DIR}" >&2
  exit 1
fi

mkdir -p "${OUT_DIR}" data/log

# Load MultiQC from environment modules when available.
if command -v module >/dev/null 2>&1; then
  module load multiqc || true
fi

if ! command -v multiqc >/dev/null 2>&1; then
  echo "ERROR: multiqc is not available in PATH." >&2
  echo "Install it (pip/conda) or load a module that provides MultiQC." >&2
  exit 1
fi

echo "Starting MultiQC at $(date)"
echo "Input:  ${STAR_DIR}"
echo "Output: ${OUT_DIR}"

# --force allows re-running without manual cleanup.
multiqc "${STAR_DIR}" \
  --outdir "${OUT_DIR}" \
  --filename "${REPORT_NAME}" \
  --title "${REPORT_TITLE}" \
  --force

echo "Done at $(date)"
echo "Report: ${OUT_DIR}/${REPORT_NAME}.html"
echo "Data:   ${OUT_DIR}/${REPORT_NAME}_data"
