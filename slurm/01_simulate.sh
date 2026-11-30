#!/bin/bash
#SBATCH --job-name=rt_simulate
#SBATCH --array=0-319
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=3:00:00
#SBATCH --output=logs/%x_%A_%a.out
# 2 contact models x 4 R0 x 40 chunks of 25 simulations = 1,000 simulations per scenario.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source slurm/env.sh
export R_PARALLEL_PORT=$((20000 + SLURM_ARRAY_TASK_ID))   # one socket port per task
export TMPDIR="$RECHECK_BASE/tmp/${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"; mkdir -p "$TMPDIR"
Rscript -e 'cat("epiworldR", as.character(packageVersion("epiworldR")), "\n")'
Rscript R/simulate_summaries.R
rm -rf "$TMPDIR"
