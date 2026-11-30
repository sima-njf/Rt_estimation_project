#!/bin/bash
#SBATCH --job-name=rt_numbers
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=3:00:00
#SBATCH --output=logs/%x_%j.out
# Tables and every number quoted in the text, written to $RECHECK_BASE/report/.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source slurm/env.sh
mkdir -p "$RECHECK_BASE/report"
Rscript R/report_numbers.R
Rscript R/paper_numbers.R > "$RECHECK_BASE/report/paper_numbers.txt"
Rscript R/paper_text_numbers.R > "$RECHECK_BASE/report/paper_text_numbers.txt"
