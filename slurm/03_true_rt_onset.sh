#!/bin/bash
#SBATCH --job-name=rt_truth_onset
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=1:00:00
#SBATCH --output=logs/%x_%j.out
# True Rt re-indexed by onset of infectiousness, for the E->I incidence series.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source slurm/env.sh
Rscript R/build_true_rt_onset.R
