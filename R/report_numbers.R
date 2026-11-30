#!/usr/bin/env Rscript
# Summary numbers, written to <RECHECK_BASE>/report/:
#   depletion_milestones.csv - per scenario: depletion day (10% infected), first
#       day the true Rt falls below one, peak day and share of agents infected
#   ridge_medians.csv - median and quartiles of estimate / true Rt for every
#       panel of the delay figures
# REPORT_COMPARE_BASE can name a second run to add to the depletion table.
suppressPackageStartupMessages({ library(dplyr); library(readr) })
B    <- Sys.getenv("RECHECK_BASE", "output")
B0   <- Sys.getenv("REPORT_COMPARE_BASE", "")   # optional: a second run to compare against
NTAG <- "n_1e+06_nsim_1000"
OUT  <- file.path(B, "report"); dir.create(OUT, showWarnings = FALSE)
first_day <- function(d, x) { i <- which(x); if (length(i)) d[i[1]] else NA_real_ }

milestones <- function(base) {
  bind_rows(lapply(c("full", "partial"), function(mt) bind_rows(lapply(c(1.5, 2, 3, 5), function(R0) {
    r0s  <- format(R0, trim = TRUE); stem <- file.path(base, "saved_data", sprintf("%s_R0_%s_%s", mt, r0s, NTAG))
    meta <- readRDS(paste0(stem, "_metadata.rds")); N <- meta$n
    # Depletion day from DEPLETION_BASE (same seeds, longer run) when it is set;
    # simulations that never reach 10% infected count as later than any day.
    dstem <- if (nzchar(DEPL_BASE)) file.path(DEPL_BASE, "saved_data", basename(stem)) else stem
    per  <- readRDS(paste0(dstem, "_total_hist.rds")) %>% arrange(sim_num, date) %>% group_by(sim_num) %>%
      summarise(d90 = first_day(date, counts / N <= 0.90), .groups = "drop") %>%
      mutate(d90 = ifelse(is.na(d90), Inf, d90))
    inc  <- readRDS(file.path(base, "prep_nsim1000", sprintf("prep_%s_R0_%s.rds", mt, r0s)))$incidence %>%
      group_by(id) %>% arrange(date, .by_group = TRUE) %>%
      summarise(peak = date[which.max(susceptible_to_exposed)], final = sum(susceptible_to_exposed) / N, .groups = "drop")
    rt1  <- readRDS(paste0(stem, "_rt_ci.rds")) %>% arrange(source_exposure_date) %>%
      filter(source_exposure_date >= 3, mean_rt < 1) %>% slice(1) %>% pull(source_exposure_date)
    data.frame(model = mt, R0 = R0, initial = round(N * meta$prevalence), ndays = meta$ndays,
               depletion_day = { m <- median(per$d90); if (is.finite(m)) m else NA },
               rt_below_1_day = if (length(rt1)) rt1 else NA, peak_day = median(inc$peak),
               final_pct = round(100 * median(inc$final), 1))
  }))))
}
DEPL_BASE <- Sys.getenv("DEPLETION_BASE", "")
m1 <- milestones(B); DEPL_BASE <- ""; m0 <- if (nzchar(B0)) milestones(B0) else NULL
write_csv(m1, file.path(OUT, "depletion_milestones.csv"))
write_csv(bind_rows(m0, m1), file.path(OUT, "depletion_milestones_both_runs.csv"))
print(as.data.frame(bind_rows(m0, m1)), row.names = FALSE)

# Median estimate / truth per ridge (calendar day = window end), all settings.
lab <- c(none = "No delay", gamma_m2 = "2 days", gamma_m3_5 = "3.5 days", gamma_m7 = "7 days")
med <- bind_rows(lapply(list.files(file.path(B, "nowcast_results_nsim1000"), "^nowcast_.*\\.rds$", full.names = TRUE), function(fp) {
  readRDS(fp) %>%
    filter(delay_scenario %in% names(lab), days_back %in% c(0, 7, 14), is.finite(rt), rt > 0, !is.na(rt_true), rt_true > 0) %>%
    mutate(day = T_today - days_back - 1L) %>% filter(day %in% c(20, 30, 40, 50, 60)) %>%
    group_by(model = model_type, transition, R0 = R0_value, method, delay = lab[delay_scenario], wait = days_back, day) %>%
    summarise(median_ratio = round(median(rt / rt_true), 3), q25 = round(quantile(rt / rt_true, 0.25), 3),
              q75 = round(quantile(rt / rt_true, 0.75), 3), n = n(), .groups = "drop")
}))
write_csv(med, file.path(OUT, "ridge_medians.csv"))
cat("\nridge medians:", nrow(med), "rows\n")
print(as.data.frame(med %>% filter(model == "full", transition == "susceptible_to_exposed", R0 == 3, delay %in% c("No delay", "3.5 days")) %>%
  select(method, delay, wait, day, median_ratio) %>% tidyr::pivot_wider(names_from = wait, names_prefix = "wait_", values_from = median_ratio)),
  row.names = FALSE)
