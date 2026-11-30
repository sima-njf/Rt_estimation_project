#!/bin/bash
#SBATCH --job-name=rt_delays
#SBATCH --array=0-15
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=6:00:00
#SBATCH --output=logs/%x_%A_%a.out
# Reporting delays: estimates from the data available on each day T = 15-75.
# One task per (contact model, R0, incidence series).
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source slurm/env.sh
export NOWCAST_PREP_SUBDIR=prep_nsim1000
export NOWCAST_OUT_SUBDIR=nowcast_results_nsim1000
export NOWCAST_T_STEP=1                  # every day
export NOWCAST_WT_N_SIM=0                # Wallinga-Teunis point estimates only
export NOWCAST_KEEP_DAYS_BACK=0,5,7,14   # windows ending this many days before T
mkdir -p "$RECHECK_BASE/$NOWCAST_OUT_SUBDIR"
Rscript R/run_nowcast_task.R
