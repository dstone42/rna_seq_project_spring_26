#!/bin/bash
#SBATCH --job-name=star_index_mm39
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --partition=kingspeak
#SBATCH --account=bmi6021
#SBATCH --qos=kingspeak
#SBATCH --output=data/log/star_index_%j.out
#SBATCH --error=data/log/star_index_%j.err

set -euo pipefail

module load star
module load samtools

echo "Job started: $(date)"
echo "Host: $(hostname)"
echo "PWD: $(pwd)"

# Mouse reference (GRCm39 / mm39) from GENCODE
REF_DIR="data/reference/gencode_mouse_m36"
INDEX_DIR="data/reference/star_index_gencode_m36"
GENOME_FA_GZ="${REF_DIR}/GRCm39.primary_assembly.genome.fa.gz"
GTF_GZ="${REF_DIR}/gencode.vM36.annotation.gtf.gz"
GENOME_FA="${REF_DIR}/GRCm39.primary_assembly.genome.fa"
GTF="${REF_DIR}/gencode.vM36.annotation.gtf"

mkdir -p "${REF_DIR}" "${INDEX_DIR}"

if [[ ! -s "${GENOME_FA_GZ}" ]]; then
  wget -O "${GENOME_FA_GZ}" \
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/GRCm39.primary_assembly.genome.fa.gz"
fi

if [[ ! -s "${GTF_GZ}" ]]; then
  wget -O "${GTF_GZ}" \
    "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.annotation.gtf.gz"
fi

if [[ ! -s "${GENOME_FA}" ]]; then
  gunzip -c "${GENOME_FA_GZ}" > "${GENOME_FA}"
fi

if [[ ! -s "${GTF}" ]]; then
  gunzip -c "${GTF_GZ}" > "${GTF}"
fi

# Infer read length from first trimmed R1 file to set sjdbOverhang = readLength-1
FIRST_R1=$(ls data/processed/*_1_paired.fastq | head -n 1)
READ_LEN=$(awk 'NR==2 {print length($0); exit}' "${FIRST_R1}")
SJDB_OVERHANG=$((READ_LEN - 1))

echo "Using read length: ${READ_LEN}"
echo "Using sjdbOverhang: ${SJDB_OVERHANG}"

STAR \
  --runMode genomeGenerate \
  --runThreadN "${SLURM_CPUS_PER_TASK}" \
  --genomeDir "${INDEX_DIR}" \
  --genomeFastaFiles "${GENOME_FA}" \
  --sjdbGTFfile "${GTF}" \
  --sjdbOverhang "${SJDB_OVERHANG}"

echo "Index build complete: ${INDEX_DIR}"
echo "Job finished: $(date)"
