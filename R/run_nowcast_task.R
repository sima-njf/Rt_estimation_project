#!/usr/bin/env Rscript
# Reporting-delay analysis for one (contact model, R0, incidence series);
# Slurm array index 0-15.
#
# For each simulation and delay scenario, every case is given a reporting delay
# once (a reporting triangle). For each day T = 15, ..., 75 the series is cut to
# the cases reported by day T, and Cori and Wallinga-Teunis are applied to it.
# The estimates are joined with the true Rt on the last day of each window;
# the figures use windows ending 0, 7 and 14 days before T (the three waits).
#
# Usage: Rscript run_nowcast_task.R [index]   (default: SLURM_ARRAY_TASK_ID)

suppressPackageStartupMessages({
  library(dplyr); library(parallel)
})

# Settings
CODE_DIR <- Sys.getenv("RT_CODE_DIR", "R")
BASE     <- Sys.getenv("RECHECK_BASE", "output")
# slurm/05_delays.sh sets the values used in the paper: every simulation, a
# daily grid of T, Wallinga-Teunis point estimates only (no intervals) and
# windows ending 0, 5, 7 or 14 days before T.
PREPDIR  <- file.path(BASE, Sys.getenv("NOWCAST_PREP_SUBDIR", "prep"))
OUTDIR   <- file.path(BASE, Sys.getenv("NOWCAST_OUT_SUBDIR", "nowcast_results"))

WINDOW    <- 7L                  # estimation window (days)
T_GRID    <- seq(15L, 75L, by = as.integer(Sys.getenv("NOWCAST_T_STEP", "2")))   # days on which an estimate is made
WT_N_SIM  <- as.integer(Sys.getenv("NOWCAST_WT_N_SIM", "100"))
KEEP_DAYS_BACK <- as.integer(strsplit(Sys.getenv("NOWCAST_KEEP_DAYS_BACK", ""), ",")[[1]])  # empty = all <= MAX_BACK
MAX_BACK  <- 21L                 # keep estimates within this many days of T
BASE_SEED <- 20260819L

source(file.path(CODE_DIR, "reporting_triangle.R"))

# Gamma delays with CV 0.75. The paper reports means of 2, 3.5 and 7 days. The
# other two scenarios are still computed because each scenario's random seed
# depends on its position in this list; removing them would change the results.
DELAY_SCENARIOS <- list(
  gamma_m1   = delay_pmf_gamma(1, 0.75),
  gamma_m2   = delay_pmf_gamma(2, 1.50),
  gamma_m3_5 = delay_pmf_gamma(3.5, 2.625),
  gamma_m4   = delay_pmf_gamma(4, 3.00),
  gamma_m7   = delay_pmf_gamma(7, 5.25)
)

# Scenario for this task
args <- commandArgs(trailingOnly = TRUE)
idx  <- if (length(args) > 0) as.integer(args[1]) else
        as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "0"))

grid <- expand.grid(
  transition = c("susceptible_to_exposed", "exposed_to_infected"),
  R0         = c(1.5, 2, 3, 5),
  model_type = c("full", "partial"),
  stringsAsFactors = FALSE
)
stopifnot(idx >= 0, idx < nrow(grid))
cfg <- grid[idx + 1L, ]

MODEL <- cfg$model_type; R0 <- cfg$R0; TRANS <- cfg$transition
COMBO <- sprintf("%s_R0_%s_%s", MODEL, format(R0, trim = TRUE), TRANS)
cat("=== TASK", idx, ":", COMBO, "===\n"); flush.console()

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
outfile <- file.path(OUTDIR, paste0("nowcast_", COMBO, ".rds"))
# If the output file already exists, only the missing values of T are
# computed (the reporting triangles do not depend on T).
existing <- NULL
T_TODO   <- T_GRID
if (file.exists(outfile)) {
  existing <- readRDS(outfile)
  T_TODO   <- setdiff(T_GRID, unique(existing$T_today))
  if (length(T_TODO) == 0) { cat("Already complete, skipping:", outfile, "\n"); quit(status = 0) }
  cat("Existing file has", length(unique(existing$T_today)), "T values; computing",
      length(T_TODO), "missing:", paste(T_TODO, collapse = " "), "\n")
}

# Simulated data
prep_file <- file.path(PREPDIR, sprintf("prep_%s_R0_%s.rds", MODEL, format(R0, trim = TRUE)))
if (!file.exists(prep_file)) {
  stop("Prep file missing: ", prep_file, "\nRun the merge step (slurm/02_merge.sh) first.")
}
prep <- readRDS(prep_file)
sim_ids     <- prep$sim_ids
gi_tbl      <- prep$gi_tbl
truth_case  <- prep$truth_case
transitions <- prep$incidence
stopifnot(TRANS %in% names(transitions))
cat("Loaded prep:", length(sim_ids), "sims,", nrow(gi_tbl), "with valid GI\n"); flush.console()

# Estimates for one simulation
run_one <- function(sim) {
  gi <- gi_tbl %>% filter(sim_num == sim)
  if (nrow(gi) == 0) return(NULL)

  inc <- transitions %>% filter(id == sim) %>% arrange(date) %>% pull(!!TRANS)
  if (sum(inc) == 0 || length(inc) < WINDOW + 9L) return(NULL)

  out <- list()

  # No reporting delay: the series is simply cut at day T.
  for (T in T_TODO) {
    if (T > length(inc)) next
    est <- estimate_rt_snapshot(inc[seq_len(T)], T, gi$mean_gi, gi$sd_gi, window = WINDOW, run_wt = TRUE, wt_n_sim = WT_N_SIM)
    if (is.null(est)) next
    est$T_today <- T
    est$delay_scenario <- "none"
    out[[length(out) + 1L]] <- est %>% filter(days_back <= MAX_BACK,
                                              !length(KEEP_DAYS_BACK) | days_back %in% KEEP_DAYS_BACK)
  }

  for (scen in names(DELAY_SCENARIOS)) {
    pmf <- DELAY_SCENARIOS[[scen]]
    set.seed(BASE_SEED + idx * 1000L + sim + which(names(DELAY_SCENARIOS) == scen) * 7919L)
    # One reporting triangle per simulation and scenario, used for every T, so
    # the data seen on a later day always include the data seen earlier.
    tri <- build_reporting_triangle(inc, pmf)

    for (T in T_TODO) {
      if (T > length(inc)) next
      obs <- snapshot_incidence(tri, T)
      est <- estimate_rt_snapshot(obs, T, gi$mean_gi, gi$sd_gi, window = WINDOW, run_wt = TRUE, wt_n_sim = WT_N_SIM)
      if (is.null(est)) next
      est$T_today <- T
      est$delay_scenario <- scen
      out[[length(out) + 1L]] <- est %>% filter(days_back <= MAX_BACK,
                                              !length(KEEP_DAYS_BACK) | days_back %in% KEEP_DAYS_BACK)
    }
  }
  if (length(out) == 0) return(NULL)

  res <- bind_rows(out)
  res$sim_id <- sim

  # True Rt for both methods: epiworldR's reproduction number, re-indexed by
  # onset of infectiousness for the E->I series. rt_true_renewal (renewal
  # equation on the true incidence) is kept for reference only.
  exposures <- transitions %>% filter(id == sim) %>% arrange(date) %>% pull(susceptible_to_exposed)
  tru <- abm_truth_by_position(truth_case %>% filter(sim_num == sim), exposures, TRANS)
  ren <- data.frame(method = "Cori", t = seq_along(inc),
                    rt_true_renewal = true_instantaneous(inc, gi$mean_gi, gi$sd_gi))

  # The estimate for the window ending on day t is compared with the true Rt on
  # day t (rt_true); rt_true_mid is the true Rt at the middle of the window.
  res %>%
    mutate(t_align = round(t_mid)) %>%
    left_join(tru, by = c("t_end" = "t")) %>%
    left_join(dplyr::rename(tru, rt_true_mid = rt_true), by = c("t_align" = "t")) %>%
    left_join(ren, by = c("method", "t_align" = "t"))
}

ncores <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")) - 1L)
cat("Running", length(sim_ids), "sims x", length(T_TODO), "T points x",
    length(DELAY_SCENARIOS), "delay scenarios + 1 zero-delay pass on", ncores, "cores...\n")
flush.console()

t0 <- Sys.time()
res_list <- mclapply(sim_ids, function(s) {
  tryCatch(run_one(s), error = function(e) {
    message("sim ", s, ": ", conditionMessage(e)); NULL
  })
}, mc.cores = ncores, mc.preschedule = FALSE)
cat("Elapsed:", format(Sys.time() - t0), "\n")

results <- bind_rows(res_list)
if (nrow(results) == 0) {
  # Nothing new when all missing values of T are beyond the end of every series.
  if (!is.null(existing)) { cat("No new rows for", COMBO, "- existing file left as is\n"); quit(status = 0) }
  cat("NO RESULTS for", COMBO, "\n"); quit(status = 1)
}
results$model_type <- MODEL
results$R0_value   <- R0
results$transition <- TRANS
if (!is.null(existing)) results <- bind_rows(existing, results)

# Write to a temporary file first so an interrupted job cannot leave a partial file.
tmpfile <- paste0(outfile, ".tmp")
saveRDS(results, tmpfile)
invisible(file.rename(tmpfile, outfile))
cat("Wrote", outfile, "-", nrow(results), "rows,",
    length(unique(results$sim_id)), "sims\n")
print(table(results$method, results$delay_scenario))
