#!/bin/bash
# Submits the whole pipeline with Slurm dependencies. Run from the repository root:
#   bash slurm/run_all.sh full        # simulate from scratch (steps 01-07)
#   bash slurm/run_all.sh from-data   # start from the released simulations (steps 04-07)
# For "from-data", first copy the released data into the output folder:
#   mkdir -p output && cp -r data/merged_150d/* output/
set -euo pipefail
MODE=${1:-from-data}
mkdir -p logs
sub() { sbatch --parsable "$@"; }
if [ "$MODE" = full ]; then
  S=$(sub slurm/01_simulate.sh)
  M=$(sub --dependency=afterok:$S slurm/02_merge.sh)
  O=$(sub --dependency=afterok:$M slurm/03_true_rt_onset.sh)
  DEP="--dependency=afterok:$M"; WAIT_O=":$O"
elif [ "$MODE" = from-data ]; then
  DEP=""; WAIT_O=""
else
  echo "usage: bash slurm/run_all.sh [full|from-data]" >&2; exit 1
fi
A=$(sub $DEP slurm/04_main.sh)
D=$(sub $DEP slurm/05_delays.sh)
F=$(sub --dependency=afterok:$A:$D$WAIT_O slurm/06_figures.sh)
N=$(sub --dependency=afterok:$A:$D$WAIT_O slurm/07_numbers.sh)
echo "submitted: main=$A delays=$D figures=$F numbers=$N"
