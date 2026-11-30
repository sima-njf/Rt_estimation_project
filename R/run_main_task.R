#!/usr/bin/env Rscript
# Cori and Wallinga-Teunis estimates from the complete incidence series, with
# complete reporting and with 70% reporting (binomial thinning of each day's
# count). Both methods use EpiEstim's 7-day windows and the generation interval
# of the simulation; the Wallinga-Teunis intervals come from wt_ci_fast()
# (reporting_triangle.R) with 100 draws.
#
# One Slurm array task per (contact model, R0, incidence series), index 0-15.
# Writes cori_wallinga_results/ (complete reporting) and
# complete_misspec_results/ (70% reporting).
suppressPackageStartupMessages({ library(dplyr); library(parallel) })
CODE_DIR <- Sys.getenv("RT_CODE_DIR", "R")
BASE     <- Sys.getenv("RECHECK_BASE", "output")
source(file.path(CODE_DIR, "reporting_triangle.R"))
REPORTING_RATE <- 0.7; BASE_SEED <- 20261004L

grid <- expand.grid(transition = c("susceptible_to_exposed", "exposed_to_infected"),
                    R0 = c(1.5, 2, 3, 5), model_type = c("full", "partial"), stringsAsFactors = FALSE)
idx  <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", commandArgs(TRUE)[1]))
cfg  <- grid[idx + 1L, ]; MODEL <- cfg$model_type; R0 <- cfg$R0; TRANS <- cfg$transition
r0s  <- format(R0, trim = TRUE)
cat("=== main analysis:", MODEL, "R0 =", r0s, TRANS, "===\n")
prep <- readRDS(file.path(BASE, "prep_nsim1000", sprintf("prep_%s_R0_%s.rds", MODEL, r0s)))

estimate_whole <- function(inc, gi) {
  T  <- length(inc); ts <- seq.int(2L, T - 6L); te <- ts + 6L
  cori <- tryCatch({
    r <- EpiEstim::estimate_R(inc, method = "parametric_si",
                              config = EpiEstim::make_config(mean_si = gi$mean_gi, std_si = gi$sd_gi))$R
    data.frame(date = r[["t_start"]], median_rt = r[["Median(R)"]],
               lower = r[["Quantile.0.025(R)"]], upper = r[["Quantile.0.975(R)"]], method = "Cori")
  }, error = function(e) NULL)
  wt <- tryCatch({
    r <- EpiEstim::wallinga_teunis(inc, method = "parametric_si",
           config = list(t_start = ts, t_end = te, mean_si = gi$mean_gi, std_si = gi$sd_gi, n_sim = 0))$R
    q <- wt_ci_fast(inc, r[["t_start"]], r[["t_end"]], gi$mean_gi, gi$sd_gi, n_sim = 100L)
    data.frame(date = r[["t_start"]], median_rt = r[["Mean(R)"]], lower = q[1, ], upper = q[2, ],
               method = "Wallinga-Teunis")
  }, error = function(e) NULL)
  dplyr::bind_rows(cori, wt)
}

run_one <- function(sim) {
  gi <- prep$gi_tbl %>% filter(sim_num == sim)
  if (nrow(gi) == 0) return(NULL)
  inc <- prep$incidence %>% filter(id == sim) %>% arrange(date) %>% pull(!!TRANS)
  if (sum(inc) == 0 || length(inc) < 7) return(NULL)
  set.seed(BASE_SEED + idx * 10000L + sim)
  under <- stats::rbinom(length(inc), inc, REPORTING_RATE)
  base <- estimate_whole(inc, gi)
  mis  <- if (sum(under) > 0) estimate_whole(under, gi) else NULL
  list(base = if (!is.null(base)) mutate(base, sim_id = sim, mean_si = gi$mean_gi, std_si = gi$sd_gi,
                                         n_transmissions = gi$n_gi),
       mis  = if (!is.null(mis)) mutate(mis, sim_id = sim))
}
ncores <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")) - 1L)
out <- mclapply(prep$sim_ids, function(s) tryCatch(run_one(s), error = function(e) NULL),
                mc.cores = ncores, mc.preschedule = FALSE)
base <- bind_rows(lapply(out, `[[`, "base")) %>%
  select(sim_id, date, median_rt, upper, lower, mean_si, std_si, n_transmissions, method)
mis  <- bind_rows(lapply(out, `[[`, "mis")) %>%
  transmute(sim_id, date, median_rt, ci_lower = lower, ci_upper = upper, method, reporting_rate = REPORTING_RATE)
for (d in c("cori_wallinga_results", "complete_misspec_results")) dir.create(file.path(BASE, d), showWarnings = FALSE)
write.csv(base, file.path(BASE, "cori_wallinga_results", sprintf("%s_R0_%s_%s.csv", MODEL, r0s, TRANS)), row.names = FALSE)
write.csv(mis,  file.path(BASE, "complete_misspec_results", sprintf("misspec_results_%s_R0_%s_%s.csv", MODEL, r0s, TRANS)), row.names = FALSE)
cat("baseline rows", nrow(base), "| misspec rows", nrow(mis), "| sims", length(unique(base$sim_id)), "\n")
