#!/bin/bash
#SBATCH --job-name=rna_seq_qc
#SBATCH --time=8:00:00              # 8 hours runtime limit
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4           # Use 4 cores for parallel processing
#SBATCH --mem=16G                   # 16GB memory
#SBATCH --partition=kingspeak       # Adjust partition as needed
#SBATCH --account=bmi6021         # Adjust account as needed
#SBATCH --qos=kingspeak
#SBATCH --output=data/log/qc_%j.out          # Output file (%j = job ID)
#SBATCH --error=data/log/qc_%j.err           # Error file

# Load required modules
module load python
# module load fastqc
# module load trimmomatic

# Print job information
echo "Job started at: $(date)"
echo "Running on node: $(hostname)"
echo "Job ID: $SLURM_JOB_ID"
echo "Working directory: $(pwd)"
echo ""

# Run the QC script
python -u qc.py

# Print completion information
echo ""
echo "Job completed at: $(date)"
