#!/bin/bash
#SBATCH --job-name=rt_merge
#SBATCH --array=0-7
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=1:00:00
#SBATCH --output=logs/%x_%A_%a.out
# One task per (contact model, R0): merges the 40 chunks into prep_nsim1000/ and saved_data/.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source slurm/env.sh
Rscript R/merge_sim_chunks.R
