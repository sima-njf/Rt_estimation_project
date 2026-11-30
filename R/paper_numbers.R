#!/usr/bin/env Rscript
# Error and coverage numbers quoted in the paper: per-simulation MAE and
# coverage over days 15-75 ("focus") and over all simulated days ("full"), and
# the daily MAE curves. Definitions are the same as in mae_coverage_analysis.R.
# Writes <RECHECK_BASE>/report/paper_mae_coverage.csv and paper_daily_mae.csv.
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
B    <- Sys.getenv("RECHECK_BASE", "output")
SHIFT <- 2L
WINDOWS <- list(focus = c(15, 75), full = c(0, Inf))   # full = every simulated day
r0s <- function(r) format(r, trim = TRUE)

load_est <- function(mt, R0, tr) {
  base <- read_csv(file.path(B, "cori_wallinga_results", sprintf("%s_R0_%s_%s.csv", mt, r0s(R0), tr)), show_col_types = FALSE) %>%
    transmute(sim_id, date = date + SHIFT, median_rt, ci_lower = lower, ci_upper = upper, method, scenario = "Complete")
  mis <- read_csv(file.path(B, "complete_misspec_results", sprintf("misspec_results_%s_R0_%s_%s.csv", mt, r0s(R0), tr)), show_col_types = FALSE) %>%
    transmute(sim_id, date = date + SHIFT, median_rt, ci_lower, ci_upper, method, scenario = "70% reporting")
  bind_rows(base, mis)
}
load_truth <- function(mt, R0, tr) {
  f <- if (tr == "exposed_to_infected") "true_rt_persim_onset_%s_R0_%s.csv" else "true_rt_persim_%s_R0_%s.csv"
  read_csv(file.path(B, "saved_data", sprintf(f, mt, r0s(R0))), show_col_types = FALSE)
}

summ <- list(); daily <- list()
for (mt in c("full", "partial")) for (tr in c("susceptible_to_exposed", "exposed_to_infected")) for (R0 in c(1.5, 2, 3, 5)) {
  j <- load_est(mt, R0, tr) %>% inner_join(load_truth(mt, R0, tr), by = c("sim_id", "date")) %>%
    filter(!is.na(median_rt), !is.na(true_rt), !is.na(ci_lower), !is.na(ci_upper))
  d <- j %>% group_by(method, scenario, date) %>%
    summarise(mae = mean(abs(true_rt - median_rt)), cov = mean(true_rt >= ci_lower & true_rt <= ci_upper),
              n = n(), .groups = "drop") %>% mutate(model = mt, transition = tr, R0 = R0)
  daily[[length(daily) + 1]] <- d
  for (w in names(WINDOWS)) {
    rg <- WINDOWS[[w]]
    summ[[length(summ) + 1]] <- d %>% filter(date >= rg[1], date <= rg[2]) %>%
      group_by(model, transition, R0, method, scenario) %>%
      summarise(MAE_persim = round(mean(mae), 3), Coverage_persim = round(mean(cov), 3), n_days = n(), .groups = "drop") %>%
      mutate(window = w)
  }
  cat(mt, tr, R0, "\n")
}
s <- bind_rows(summ); dd <- bind_rows(daily)
write_csv(s, file.path(B, "report", "paper_mae_coverage.csv"))
write_csv(dd, file.path(B, "report", "paper_daily_mae.csv"))
cat("\nFocus window (15-75), MAE_persim:\n")
print(as.data.frame(s %>% filter(window == "focus") %>% select(-Coverage_persim, -n_days, -window) %>%
  pivot_wider(names_from = R0, values_from = MAE_persim) %>% arrange(transition, model, method, scenario)), row.names = FALSE)
cat("\nFull simulation, MAE_persim:\n")
print(as.data.frame(s %>% filter(window == "full") %>% select(-Coverage_persim, -n_days, -window) %>%
  pivot_wider(names_from = R0, values_from = MAE_persim) %>% arrange(transition, model, method, scenario)), row.names = FALSE)
cat("\nCoverage_persim, complete reporting:\n")
print(as.data.frame(s %>% filter(scenario == "Complete") %>% select(model, transition, method, R0, window, Coverage_persim) %>%
  pivot_wider(names_from = c(window, R0), values_from = Coverage_persim) %>% arrange(transition, model, method)), row.names = FALSE)
