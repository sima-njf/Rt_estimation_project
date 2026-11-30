#!/bin/bash
#SBATCH --job-name=rt_main
#SBATCH --array=0-15
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=3:00:00
#SBATCH --output=logs/%x_%A_%a.out
# Cori and Wallinga-Teunis on the complete series and with 70% reporting.
# One task per (contact model, R0, incidence series).
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source slurm/env.sh
Rscript R/run_main_task.R
