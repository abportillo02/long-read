#!/bin/bash
#SBATCH --job-name=5hmc_regions
#SBATCH --output=5hmc_regions_%j.out
#SBATCH --error=5hmc_regions_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=abportillo@coh.org

set -euo pipefail

echo "========================================"
echo "5hmC candidate region calling"
echo "Job ID: $SLURM_JOB_ID"
echo "Node: $(hostname)"
echo "Started: $(date)"
echo "========================================"

# Activate conda/mamba
source ~/miniconda3/etc/profile.d/conda.sh
conda activate mamba_abner_BC

# Go to the directory containing the Python script
cd /net/nfs-irwrsrchnas01/labs/yunroseli_grp/mchosco/Abner/emseq-test

# Run all four conditions
python call_5hmc.py --null-permutations 3

echo "========================================"
echo "Finished: $(date)"
echo "========================================"