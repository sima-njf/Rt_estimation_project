#!/usr/bin/env Rscript
# Simulates one chunk of epidemics and saves the summaries used by the analysis.
#
# Each Slurm array task runs SIM_CHUNK (default 25) simulations for one contact
# model ("full" = homogeneous mixing, "partial" = Erdos-Renyi network) and one
# R0: 2 models x 4 R0 x 40 chunks = 320 tasks and 1,000 simulations per scenario.
#
# The full transmission record is too large to keep at n = 10^6, so each task
# saves only what the analysis needs:
#   incidence  - daily S->E and E->I counts
#   gi_tbl     - mean and SD of the generation interval in each simulation
#   truth_case - true Rt: mean number of secondary infections of the agents
#                infected on each day
#   S_hist     - number of susceptible agents on each day
# merge_sim_chunks.R combines the chunks of each scenario.
#
# Settings (environment variables): SIM_N, SIM_PREV, SIM_NDAYS, SIM_CHUNK and
# RECHECK_BASE (output folder). slurm/env.sh has the values used in the paper.
suppressPackageStartupMessages({
  library(epiworldR); library(dplyr); library(tidyr); library(igraph)
})
BASE     <- Sys.getenv("RECHECK_BASE", "output")
N        <- as.numeric(Sys.getenv("SIM_N", "1e6"))
PREV     <- as.numeric(Sys.getenv("SIM_PREV", "0.001"))    # initial prevalence (the paper uses 1e-4, i.e. 100 agents)
NSIM     <- 1000L
CHUNK    <- as.integer(Sys.getenv("SIM_CHUNK", "25"))
N_CHUNKS <- NSIM %/% CHUNK
NDAYS    <- as.integer(Sys.getenv("SIM_NDAYS", "150")); SEED <- 1234L
CONTACT  <- 20; DEG <- 20; RECOV <- 1 / 7; INCUB <- 4
OUT      <- file.path(BASE, "sim_chunks"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

grid <- expand.grid(chunk = seq_len(N_CHUNKS) - 1L, R0 = c(1.5, 2, 3, 5),
                    model_type = c("full", "partial"), stringsAsFactors = FALSE)
idx <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", commandArgs(TRUE)[1]))
cfg <- grid[idx + 1L, ]
MODEL <- cfg$model_type; R0 <- cfg$R0; CH <- cfg$chunk
outfile <- file.path(OUT, sprintf("chunk_%s_R0_%s_%03d.rds", MODEL, format(R0, trim = TRUE), CH))
if (file.exists(outfile)) { cat("Already done:", outfile, "\n"); quit(status = 0) }
cat(sprintf("=== %s R0=%s chunk %d/%d (sims %d-%d), n=%g, prevalence=%g ===\n",
            MODEL, R0, CH + 1L, N_CHUNKS, CH * CHUNK + 1L, (CH + 1L) * CHUNK, N, PREV))

if (MODEL == "full") {
  model <- ModelSEIRCONN(name = "Covid", n = N, prevalence = PREV, contact_rate = CONTACT,
                         transmission_rate = R0 * RECOV / CONTACT, recovery_rate = RECOV,
                         incubation_days = INCUB)
} else {
  # A single network (fixed seed) is used for every chunk and every R0.
  set.seed(SEED)
  g   <- erdos.renyi.game(n = N, p.or.m = DEG / (N - 1), type = "gnp", directed = FALSE)
  el  <- apply(as_edgelist(g, names = FALSE), 2, as.integer) - 1L
  rm(g); invisible(gc())
  model <- ModelSEIR(name = "Covid ER", prevalence = PREV, transmission_rate = R0 * RECOV / DEG,
                     incubation_days = INCUB, recovery_rate = RECOV)
  agents_from_edgelist(model = model, source = el[, 1], target = el[, 2], size = as.integer(N), directed = FALSE)
  rm(el); invisible(gc())
}

nthreads <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))
saver <- make_saver("total_hist", "transmission", "transition")
t0 <- Sys.time()
# Distinct, non-overlapping seed range per chunk.
run_multiple(model, ndays = NDAYS, nsims = CHUNK, seed = SEED + 100000L * CH, saver = saver,
             nthreads = nthreads, verbose = FALSE)
# Reading the results starts a local socket cluster; tasks sharing a node can
# clash on its port, so retry a few times.
res <- NULL
for (attempt in 1:5) {
  res <- tryCatch(run_multiple_get_results(model, nthreads = nthreads), error = function(e) {
    message("read attempt ", attempt, " failed: ", conditionMessage(e)); NULL })
  if (!is.null(res)) break
  Sys.sleep(runif(1, 5, 30))
}
if (is.null(res)) stop("could not read simulation results after 5 attempts")
cat("simulated + read in", format(Sys.time() - t0), "\n")
offset <- CH * CHUNK                      # global sim ids 1..1000

# Daily incidence by transition
inc <- res$transition %>%
  rename(id = sim_num) %>%
  unite("transition", from, to, sep = " to ") %>%
  pivot_wider(names_from = transition, values_from = counts, values_fill = list(counts = 0))
colnames(inc) <- tolower(gsub(" ", "_", colnames(inc)))
inc$date <- floor(inc$date)
for (col in grep("_to_", colnames(inc), value = TRUE)) inc[[col]] <- floor(inc[[col]])
inc <- inc %>% mutate(id = id + offset) %>%
  select(id, date, any_of(c("susceptible_to_exposed", "exposed_to_infected"))) %>% arrange(id, date)

# Generation interval and true Rt from the infector-infectee pairs
# (source == -1: agents infected at the start, with no recorded infector)
tr <- res$transmission %>% select(sim_num, date, source, source_exposure_date)
res$transmission <- NULL
gi_tbl <- tr %>% filter(source != -1) %>% mutate(gi = date - source_exposure_date) %>%
  filter(gi > 0) %>% group_by(sim_num) %>%
  summarise(mean_gi = mean(gi), sd_gi = sd(gi), n_gi = n(), .groups = "drop") %>%
  filter(is.finite(mean_gi), is.finite(sd_gi), sd_gi > 0.1, mean_gi > 0.5, mean_gi < 40) %>%
  mutate(sim_num = sim_num + offset)
truth_case <- full_join(
  tr %>% filter(source != -1) %>% count(sim_num, t = source_exposure_date, name = "n_offspring"),
  tr %>% count(sim_num, t = date, name = "n_cohort"), by = c("sim_num", "t")) %>%
  mutate(across(c(n_offspring, n_cohort), ~ replace_na(.x, 0))) %>%
  filter(n_cohort > 0) %>%
  transmute(sim_num = sim_num + offset, t, rt_true = n_offspring / n_cohort, method = "Wallinga-Teunis")
rm(tr); invisible(gc())

S_hist <- res$total_hist %>% filter(state == "Susceptible") %>%
  transmute(sim_num = sim_num + offset, date, S = counts)

saveRDS(list(model_type = MODEL, R0 = R0, n = N, prevalence = PREV, ndays = NDAYS, chunk = CH,
             sim_ids = sort(unique(inc$id)), incidence = inc, gi_tbl = gi_tbl,
             truth_case = truth_case, S_hist = S_hist), paste0(outfile, ".tmp"))
# Write to a temporary file first, so an interrupted task cannot leave a
# partial chunk that a restarted task would then skip.
invisible(file.rename(paste0(outfile, ".tmp"), outfile))
unlink(dirname(saver$fn), recursive = TRUE)     # epiworldR's temporary per-simulation files
cat("Wrote", outfile, "| sims", length(unique(inc$id)), "| total", format(Sys.time() - t0), "\n")
