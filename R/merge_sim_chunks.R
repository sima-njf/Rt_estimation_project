#!/usr/bin/env Rscript
# Combines the 40 simulation chunks of one scenario into the files read by the
# analysis scripts:
#   prep_nsim1000/prep_<model>_R0_<r0>.rds            incidence, generation intervals, true Rt
#   saved_data/true_rt_persim_<model>_R0_<r0>.csv     true Rt per simulation and day
#   saved_data/<model>_R0_<r0>_<NTAG>_rt_ci.rds       true Rt summarised across simulations
#   saved_data/<model>_R0_<r0>_<NTAG>_total_hist.rds  susceptible agents per day
#   saved_data/<model>_R0_<r0>_<NTAG>_metadata.rds    simulation settings
# One Slurm array task per scenario (index 0-7).
suppressPackageStartupMessages(library(dplyr))
BASE <- Sys.getenv("RECHECK_BASE", "output")
NTAG <- Sys.getenv("RECHECK_NTAG", "n_1e+06_nsim_1000")
grid <- expand.grid(R0 = c(1.5, 2, 3, 5), model_type = c("full", "partial"), stringsAsFactors = FALSE)
idx  <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", commandArgs(TRUE)[1]))
MODEL <- grid$model_type[idx + 1L]; R0 <- grid$R0[idx + 1L]; r0s <- format(R0, trim = TRUE)

files <- sort(list.files(file.path(BASE, "sim_chunks"), sprintf("^chunk_%s_R0_%s_[0-9]+\\.rds$", MODEL, r0s),
                         full.names = TRUE))
cat(MODEL, "R0 =", r0s, ":", length(files), "chunks\n")
n_expected <- as.integer(Sys.getenv("SIM_N_CHUNKS", "40"))   # 1000 sims / 25 per chunk
if (length(files) != n_expected) stop("expected ", n_expected, " chunks, found ", length(files))
ch <- lapply(files, readRDS)
grab <- function(nm) dplyr::bind_rows(lapply(ch, `[[`, nm))

prep <- list(model_type = MODEL, R0 = R0, sim_ids = sort(unlist(lapply(ch, `[[`, "sim_ids"))),
             gi_tbl = grab("gi_tbl"), truth_case = grab("truth_case"), incidence = grab("incidence"))
cat("sims:", length(prep$sim_ids), "| with GI:", nrow(prep$gi_tbl), "\n")
dir.create(file.path(BASE, "prep_nsim1000"), recursive = TRUE, showWarnings = FALSE)
saveRDS(prep, file.path(BASE, "prep_nsim1000", sprintf("prep_%s_R0_%s.rds", MODEL, r0s)))

sd <- file.path(BASE, "saved_data"); dir.create(sd, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(sd, sprintf("%s_R0_%s_%s", MODEL, r0s, NTAG))
write.csv(prep$truth_case %>% transmute(sim_id = sim_num, date = t, true_rt = rt_true),
          file.path(sd, sprintf("true_rt_persim_%s_R0_%s.csv", MODEL, r0s)), row.names = FALSE)
saveRDS(prep$truth_case %>% group_by(source_exposure_date = t) %>%
          summarise(mean_rt = mean(rt_true), ci_lower = quantile(rt_true, 0.025),
                    ci_upper = quantile(rt_true, 0.975), n = n(), .groups = "drop"),
        paste0(stem, "_rt_ci.rds"))
saveRDS(grab("S_hist") %>% transmute(sim_num, date, nviruses = 1L, state = "Susceptible", counts = S),
        paste0(stem, "_total_hist.rds"))
saveRDS(list(model_type = MODEL, n = ch[[1]]$n, prevalence = ch[[1]]$prevalence, R0 = R0,
             ndays = if (is.null(ch[[1]]$ndays)) 150L else ch[[1]]$ndays, nsim = length(prep$sim_ids),
             network_type = if (MODEL == "partial") "Erdos-Renyi" else "Full Contact"),
        paste0(stem, "_metadata.rds"))
cat("done\n")
