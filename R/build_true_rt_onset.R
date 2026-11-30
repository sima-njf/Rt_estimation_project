#!/usr/bin/env Rscript
# True Rt for the onset-based (E->I) incidence series.
#
# truth_case gives the mean number of secondary infections of the agents
# infected on each day (S->E). Estimates from the E->I series refer to agents
# grouped by the day they became infectious, so the true Rt is re-indexed with
# the latent-period distribution (truth_case_by_onset() in reporting_triangle.R).
#
# Writes to saved_data/:
#   true_rt_persim_onset_<model>_R0_<r0>.csv   sim_id, date, true_rt
#   <model>_R0_<r0>_<NTAG>_rt_ci_onset.rds     mean and 2.5-97.5% range across simulations
# date is the calendar day (first simulated day = 0).
suppressPackageStartupMessages(library(dplyr))
CODE_DIR <- Sys.getenv("RT_CODE_DIR", "R")
BASE     <- Sys.getenv("RECHECK_BASE", "output")
NTAG     <- Sys.getenv("RECHECK_NTAG", "n_1e+06_nsim_1000")   # simulation-set tag in file names
source(file.path(CODE_DIR, "reporting_triangle.R"))

for (mt in c("full", "partial")) for (R0 in c(1.5, 2, 3, 5)) {
  r0s  <- format(R0, trim = TRUE)
  prep <- readRDS(file.path(BASE, "prep_nsim1000", sprintf("prep_%s_R0_%s.rds", mt, r0s)))
  per_sim <- lapply(prep$sim_ids, function(s) {
    exposures <- prep$incidence %>% filter(id == s) %>% arrange(date) %>% pull(susceptible_to_exposed)
    tr <- abm_truth_by_position(prep$truth_case %>% filter(sim_num == s), exposures, "exposed_to_infected")
    tr %>% transmute(sim_id = s, date = t - 1L, true_rt = rt_true) %>% filter(!is.na(true_rt))
  }) %>% bind_rows()
  write.csv(per_sim, file.path(BASE, "saved_data", sprintf("true_rt_persim_onset_%s_R0_%s.csv", mt, r0s)), row.names = FALSE)
  ens <- per_sim %>% group_by(date) %>%
    summarise(mean_rt = mean(true_rt), ci_lower = quantile(true_rt, 0.025),
              ci_upper = quantile(true_rt, 0.975), n = n(), .groups = "drop")
  saveRDS(ens, file.path(BASE, "saved_data", sprintf("%s_R0_%s_%s_rt_ci_onset.rds", mt, r0s, NTAG)))
  cat(sprintf("%s R0=%s: %d sims, %d rows\n", mt, r0s, length(unique(per_sim$sim_id)), nrow(per_sim)))
}
