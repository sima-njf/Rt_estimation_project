#!/usr/bin/env Rscript
# Prints every number quoted in the text of the paper, so a rerun can be checked
# against the text. Run report_numbers.R and paper_numbers.R first.
# slurm/07_numbers.sh saves the output as <RECHECK_BASE>/report/paper_text_numbers.txt.
# Sections:
#   1. early true Rt (median over days 5-15) and generation interval per scenario
#   2. depletion and peak days
#   3. true Rt and estimates on day 20, and the first day each falls below one
#   4. features of the daily MAE curves
#   5. medians of estimate / true Rt for the delay figures
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tidyr) })
B <- Sys.getenv("RECHECK_BASE", "output")
r0s <- function(r) format(r, trim = TRUE)
models <- c("full", "partial"); trs <- c("exposed_to_infected", "susceptible_to_exposed"); R0s <- c(1.5, 2, 3, 5)
cat("Run:", B, "\n")

cat("\n== 1. Realised early true Rt (median, days 5-15) and pooled generation interval\n")
for (mt in models) {
  er <- sapply(R0s, function(R0) {
    x <- read_csv(file.path(B, "saved_data", sprintf("true_rt_persim_%s_R0_%s.csv", mt, r0s(R0))), show_col_types = FALSE)
    round(median(x$true_rt[x$date >= 5 & x$date <= 15]), 2) })
  gi <- sapply(R0s, function(R0) {
    g <- readRDS(file.path(B, "prep_nsim1000", sprintf("prep_%s_R0_%s.rds", mt, r0s(R0))))$gi_tbl
    sprintf("%.2f (sd %.2f)", mean(g$mean_gi), mean(g$sd_gi)) })
  cat(sprintf("%-7s early Rt R0 1.5/2/3/5: %s | GI mean: %s\n", mt, paste(er, collapse = " / "), paste(gi, collapse = " / ")))
}

cat("\n== 2. Depletion (10% infected), Rt < 1, peak day, % infected by the last day\n")
print(as.data.frame(read_csv(file.path(B, "report", "depletion_milestones.csv"), show_col_types = FALSE)), row.names = FALSE)

cat("\n== 3. Day 20: median truth vs median estimate; first day (>= 15) below one; complete reporting\n")
for (mt in models) for (tr in trs) for (R0 in R0s) {
  est <- read_csv(file.path(B, "cori_wallinga_results", sprintf("%s_R0_%s_%s.csv", mt, r0s(R0), tr)), show_col_types = FALSE) %>%
    mutate(date = date + 2L)
  tf <- if (tr == "exposed_to_infected") "true_rt_persim_onset_%s_R0_%s.csv" else "true_rt_persim_%s_R0_%s.csv"
  te <- read_csv(file.path(B, "saved_data", sprintf(tf, mt, r0s(R0))), show_col_types = FALSE) %>%
    group_by(date) %>% summarise(t = median(true_rt), .groups = "drop")
  es <- est %>% filter(is.finite(median_rt)) %>% group_by(method, date) %>% summarise(e = median(median_rt), .groups = "drop")
  a  <- function(m, dd) es$e[es$method == m & es$date == dd]
  x1 <- function(v, dd) { i <- which(v < 1 & dd >= 15); if (length(i)) dd[i[1]] else NA }
  t20 <- te$t[te$date == 20]
  cat(sprintf("%-7s %-3s R0=%-3s: day20 truth %.2f Cori %.2f (%+.0f%%) WT %.2f (%+.0f%%) | below 1 from day: truth %s Cori %s WT %s\n",
              mt, substr(tr, 1, 3), r0s(R0), t20, a("Cori", 20), 100 * (a("Cori", 20) / t20 - 1),
              a("Wallinga-Teunis", 20), 100 * (a("Wallinga-Teunis", 20) / t20 - 1), x1(te$t, te$date),
              x1(es$e[es$method == "Cori"], es$date[es$method == "Cori"]),
              x1(es$e[es$method == "Wallinga-Teunis"], es$date[es$method == "Wallinga-Teunis"])))
}

cat("\n== 4. Daily MAE (complete reporting): Cori hump (days 30-75), day-15 MAE, first day > 20 with WT < Cori, tail (> day 75) max\n")
d <- read_csv(file.path(B, "report", "paper_daily_mae.csv"), show_col_types = FALSE)
for (mt in models) for (tr in trs) for (R0 in R0s) {
  x  <- d %>% filter(model == mt, transition == tr, R0 == !!R0, scenario == "Complete")
  c1 <- x %>% filter(method == "Cori", date >= 30, date <= 75) %>% slice_max(mae, n = 1, with_ties = FALSE)
  j  <- inner_join(x %>% filter(method == "Cori", date >= 15, date <= 75), x %>% filter(method == "Wallinga-Teunis", date >= 15, date <= 75),
                   by = "date", suffix = c(".c", ".w")) %>% arrange(date)
  cross <- j$date[which(j$mae.w < j$mae.c & j$date > 20)][1]
  tc <- x %>% filter(method == "Cori", date > 75) %>% slice_max(mae, n = 1, with_ties = FALSE)
  tw <- x %>% filter(method == "Wallinga-Teunis", date > 75) %>% slice_max(mae, n = 1, with_ties = FALSE)
  cat(sprintf("%-7s %-3s R0=%-3s: Cori hump %.2f @%d | day15 C %.2f W %.2f | WT<Cori from day %s | tail max C %.2f @%d (n=%d), W %.2f @%d (last day %d)\n",
              mt, substr(tr, 1, 3), r0s(R0), c1$mae, as.integer(c1$date), j$mae.c[1], j$mae.w[1], cross,
              tc$mae, as.integer(tc$date), tc$n, tw$mae, as.integer(tw$date), as.integer(max(x$date))))
}

cat("\n== 5. Ridge medians (estimate / true Rt on day t); columns = target day\n")
rm_ <- read_csv(file.path(B, "report", "ridge_medians.csv"), show_col_types = FALSE)
w <- rm_ %>% select(model, transition, R0, method, delay, wait, day, median_ratio) %>%
  mutate(transition = substr(transition, 1, 3)) %>%
  pivot_wider(names_from = day, values_from = median_ratio) %>% arrange(model, transition, R0, method, delay, wait)
options(width = 200); print(as.data.frame(w), row.names = FALSE)
cat("\nRidge groups with fewer than 1000 simulations:", sum(rm_$n < 1000), "\n")
