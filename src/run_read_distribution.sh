#!/bin/bash
#SBATCH --job-name=rseqc_read_distribution
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --partition=kingspeak
#SBATCH --account=bmi6021
#SBATCH --qos=kingspeak
#SBATCH --output=data/log/read_distribution_%j.out
#SBATCH --error=data/log/read_distribution_%j.err

set -euo pipefail

# Usage:
#   sbatch src/run_read_distribution.sh [BAM_DIR] [GTF] [OUT_DIR]
#   bash src/run_read_distribution.sh [BAM_DIR] [GTF] [OUT_DIR]
#
# Defaults:
#   BAM_DIR = data/aligned/star
#   GTF     = data/reference/gencode_mouse_m36/gencode.vM36.annotation.gtf
#   OUT_DIR = data/stats/rseqc/read_distribution

source ~/scratch/miniconda3/bin/activate

conda activate rseqc

BAM_DIR="${1:-data/aligned/star}"
GTF="${2:-data/reference/gencode_mouse_m36/gencode.vM36.annotation.gtf}"
OUT_DIR="${3:-data/stats/rseqc/read_distribution}"
LOG_DIR="data/log"
BED12="${GTF%.gtf}.bed12"

mkdir -p "${OUT_DIR}" "${LOG_DIR}"

# Load modules when available
if command -v module >/dev/null 2>&1; then
  module load python || true
  module load UCSCgenomeutilities || true
fi

if ! command -v read_distribution.py >/dev/null 2>&1; then
  echo "ERROR: read_distribution.py not found in PATH." >&2
  echo "Install RSeQC (e.g. pip/conda/module) and retry." >&2
  exit 1
fi

if [[ ! -d "${BAM_DIR}" ]]; then
  echo "ERROR: BAM directory not found: ${BAM_DIR}" >&2
  exit 1
fi

if [[ ! -s "${GTF}" ]]; then
  echo "ERROR: GTF not found or empty: ${GTF}" >&2
  exit 1
fi

# Build BED12 annotation required by RSeQC read_distribution.py
if [[ ! -s "${BED12}" ]]; then
  echo "Converting GTF to BED12: ${BED12}"

  if command -v gtf2bed.py >/dev/null 2>&1; then
    # Older RSeQC installations include this helper.
    gtf2bed.py < "${GTF}" > "${BED12}"
  elif command -v gtfToGenePred >/dev/null 2>&1 && command -v genePredToBed >/dev/null 2>&1; then
    # Fallback path using UCSC tools.
    TMP_GP="${OUT_DIR}/$(basename "${GTF}").genePred"
    gtfToGenePred -genePredExt "${GTF}" "${TMP_GP}"
    genePredToBed "${TMP_GP}" "${BED12}"
    rm -f "${TMP_GP}"
  else
    echo "ERROR: Could not convert GTF to BED12." >&2
    echo "Need either gtf2bed.py OR both gtfToGenePred and genePredToBed in PATH." >&2
    exit 1
  fi
fi

shopt -s nullglob
bams=("${BAM_DIR}"/*.Aligned.sortedByCoord.out.bam)
if [[ ${#bams[@]} -eq 0 ]]; then
  echo "ERROR: No STAR BAM files found in ${BAM_DIR}" >&2
  exit 1
fi

echo "Found ${#bams[@]} BAM files"
echo "Running RSeQC read_distribution.py ..."

for bam in "${bams[@]}"; do
  sample="$(basename "${bam}" .Aligned.sortedByCoord.out.bam)"
  out_txt="${OUT_DIR}/${sample}.read_distribution.txt"

  if [[ -s "${out_txt}" ]]; then
    echo "Skipping ${sample} (already exists)"
    continue
  fi

  echo "Processing ${sample}"
  read_distribution.py -i "${bam}" -r "${BED12}" > "${out_txt}"
done

echo "Parsing per-sample summaries..."
python src/parse_read_distribution.py \
  --input-dir "${OUT_DIR}" \
  --output "${OUT_DIR}/read_distribution_summary.tsv"

echo "Done."
echo "Per-sample outputs: ${OUT_DIR}/*.read_distribution.txt"
echo "Summary table:     ${OUT_DIR}/read_distribution_summary.tsv"
