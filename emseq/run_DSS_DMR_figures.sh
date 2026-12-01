#!/bin/bash
#SBATCH --job-name=DSS_DMR_plots
#SBATCH --output=DSS_DMR_plots_%j.out
#SBATCH --error=DSS_DMR_plots_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=abportillo@coh.org

module load R

Rscript visualize_DSS_DMRs.R

