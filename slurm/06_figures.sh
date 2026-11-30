#!/bin/bash
#SBATCH --job-name=rt_figures
#SBATCH --cpus-per-task=2
#SBATCH --mem=128G
#SBATCH --time=4:00:00
#SBATCH --output=logs/%x_%j.out
# Figures 3, 6-8 and S2-S10. Needs about 128 GB because it reads every
# estimate of the delay analysis.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source slurm/env.sh
Rscript -e 'source("R/paper_figures.R"); make_all_figures()'
Rscript R/mae_coverage_analysis.R
Rscript R/illustration_incidence.R
