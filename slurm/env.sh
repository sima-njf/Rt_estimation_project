# Settings shared by every step. Edit the module line for your cluster.
# Run all steps from the repository root; sbatch picks up the account and
# partition from SBATCH_ACCOUNT / SBATCH_PARTITION if you export them.
module load R/4.5.2 2>/dev/null || true
export RT_CODE_DIR="${RT_CODE_DIR:-$PWD/R}"
export RECHECK_BASE="${RECHECK_BASE:-$PWD/output}"          # all results are written here
export RECHECK_NTAG="${RECHECK_NTAG:-n_1e+06_nsim_1000}"    # tag in the simulation file names
export SIM_N="${SIM_N:-1e6}"                                # population size
export SIM_PREV="${SIM_PREV:-0.0001}"                       # 100 initially exposed agents
export SIM_NDAYS="${SIM_NDAYS:-150}"                        # simulated days
# Depletion day at R0 = 1.5 falls after day 150; it is read from the same
# epidemics continued to 250 days (released in data/continuation_250d).
export DEPLETION_BASE="${DEPLETION_BASE:-$PWD/data/continuation_250d}"
mkdir -p "$RECHECK_BASE" logs
