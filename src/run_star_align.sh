#!/bin/bash
#SBATCH --job-name=star_align_mm39
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --partition=kingspeak
#SBATCH --account=bmi6021
#SBATCH --qos=kingspeak
#SBATCH --output=data/log/%A/star_align_%a.out
#SBATCH --error=data/log/%A/star_align_%a.err

set -euo pipefail

module load star
module load samtools

INDEX_DIR="data/reference/star_index_gencode_m36"
SAMPLE_LIST="sra.txt"
IN_DIR="data/processed"
OUT_DIR="data/aligned/star"
TWOPASS_MODE="${TWOPASS_MODE:-Basic}"
STAR_RAM_BYTES="${STAR_RAM_BYTES:-50000000000}"

mkdir -p "${OUT_DIR}"

if [[ ! -d "${INDEX_DIR}" ]]; then
  echo "ERROR: STAR index not found at ${INDEX_DIR}"
  echo "Run run_star_index.sh first."
  exit 1
fi

mapfile -t SAMPLES < "${SAMPLE_LIST}"

if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  echo "ERROR: This script is intended to run as a SLURM array job."
  echo "Use run_star_align_submit.sh to submit it."
  exit 1
fi

SAMPLE="${SAMPLES[$SLURM_ARRAY_TASK_ID]}"

R1="${IN_DIR}/${SAMPLE}_1_paired.fastq"
R2="${IN_DIR}/${SAMPLE}_2_paired.fastq"
PREFIX="${OUT_DIR}/${SAMPLE}."

if [[ ! -s "${R1}" || ! -s "${R2}" ]]; then
  echo "ERROR: Missing trimmed FASTQ for ${SAMPLE}"
  echo "Checked: ${R1} and ${R2}"
  exit 1
fi

echo "Aligning sample: ${SAMPLE}"
echo "R1: ${R1}"
echo "R2: ${R2}"
echo "Two-pass mode: ${TWOPASS_MODE}"
echo "BAM sort RAM cap (bytes): ${STAR_RAM_BYTES}"

STAR \
  --genomeDir "${INDEX_DIR}" \
  --readFilesIn "${R1}" "${R2}" \
  --runThreadN "${SLURM_CPUS_PER_TASK}" \
  --twopassMode "${TWOPASS_MODE}" \
  --limitBAMsortRAM "${STAR_RAM_BYTES}" \
  --outSAMtype BAM SortedByCoordinate \
  --quantMode GeneCounts \
  --outFileNamePrefix "${PREFIX}"

samtools index "${PREFIX}Aligned.sortedByCoord.out.bam"

echo "Done: ${SAMPLE}"
