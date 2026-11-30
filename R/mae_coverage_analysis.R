# Daily mean absolute error (MAE) and coverage of the 95% intervals over days
# 15-75, for each contact model, incidence series, R0, method and reporting
# scenario (complete or 70%):
#   MAE (per simulation):      mean over simulations of |true Rt - estimate|
#   coverage (per simulation): share of simulations whose 95% interval contains the true Rt
#   MAE and coverage of the means: the same, using the means across simulations
# Writes the daily figures (mae_persim_* are Figs S7-S10) and
# mae_coverage_summary.csv to <RECHECK_BASE>/paper_figures.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

# Settings
SCRATCH      <- Sys.getenv("RECHECK_BASE", "output")
OUT_DIR      <- file.path(SCRATCH, "paper_figures")
BASELINE_DIR <- file.path(SCRATCH, "cori_wallinga_results")
MISSPEC_DIR  <- file.path(SCRATCH, "complete_misspec_results")
ABM_DIR      <- file.path(SCRATCH, "saved_data")

R0_VALUES   <- c(1.5, 2.0, 3.0, 5.0)
MODEL_TYPES <- c("full", "partial")
TRANSITIONS <- c("susceptible_to_exposed", "exposed_to_infected")
DAY_RANGE   <- c(15, 75)   # days shown in the figures

r0_str <- function(r) if (r == as.integer(r)) as.integer(r) else r

COLORS <- c(
  "Cori: Real Data"                = "#C0392B",
  "Cori: 70% Reporting"            = "#F1C40F",
  "Wallinga-Teunis: Real Data"     = "#1F6FB2",
  "Wallinga-Teunis: 70% Reporting" = "#8E44AD"
)
LINETYPES <- c(
  "Cori: Real Data"                = "solid",
  "Cori: 70% Reporting"            = "dotted",
  "Wallinga-Teunis: Real Data"     = "solid",
  "Wallinga-Teunis: 70% Reporting" = "dotted"
)

# Same theme as paper_figures.R.
paper_theme <- function(base_size = 15) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 4, hjust = 0),
      plot.subtitle    = element_text(size = base_size - 2, color = "grey30", hjust = 0,
                                      margin = margin(b = 10)),
      axis.title       = element_text(size = base_size),
      axis.text        = element_text(size = base_size - 3),
      strip.background = element_rect(fill = "grey90", color = NA),
      strip.text       = element_text(face = "bold", size = base_size - 2),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
      legend.position  = "bottom",
      legend.text      = element_text(size = base_size - 2),
      legend.key.width = unit(1.6, "lines")
    )
}

# Loading results
# Estimates are compared with the true Rt at the middle day of their 7-day
# window, t_start + 2 (see paper_figures.R).
EST_DATE_SHIFT <- 2L

# For the E->I series the true Rt is indexed by onset of infectiousness
# (build_true_rt_onset.R).
load_true_rt <- function(model_type, R0_val, transition = "susceptible_to_exposed") {
  fp <- file.path(ABM_DIR, paste0(if (transition == "exposed_to_infected") "true_rt_persim_onset_" else "true_rt_persim_",
                                  model_type, "_R0_", r0_str(R0_val), ".csv"))
  if (!file.exists(fp)) {
    cat("  [WARN] Missing pre-processed file:", basename(fp), "\n")
    return(NULL)
  }
  read_csv(fp, show_col_types = FALSE)
}

load_baseline <- function(model_type, R0_val, transition) {
  fp <- file.path(BASELINE_DIR, paste0(model_type, "_R0_", r0_str(R0_val), "_", transition, ".csv"))
  if (!file.exists(fp)) return(NULL)
  read_csv(fp, show_col_types = FALSE) %>%
    rename(ci_lower = lower, ci_upper = upper) %>%
    select(sim_id, date, median_rt, ci_lower, ci_upper, method) %>%
    mutate(date = date + EST_DATE_SHIFT, scenario_label = paste0(method, ": Real Data"))
}

load_misspec <- function(model_type, R0_val, transition) {
  fp <- file.path(MISSPEC_DIR, paste0("misspec_results_", model_type, "_R0_", r0_str(R0_val), "_", transition, ".csv"))
  if (!file.exists(fp)) return(NULL)
  read_csv(fp, show_col_types = FALSE) %>%
    select(sim_id, date, median_rt, ci_lower, ci_upper, method) %>%
    mutate(date = date + EST_DATE_SHIFT, scenario_label = paste0(method, ": 70% Reporting"))
}

# Metrics
compute_metrics <- function(est_df, true_rt_df, day_min, day_max) {
  joined <- est_df %>%
    inner_join(true_rt_df, by = c("sim_id", "date")) %>%
    filter(date >= day_min, date <= day_max,
           !is.na(median_rt), !is.na(true_rt), !is.na(ci_lower), !is.na(ci_upper))
  if (nrow(joined) == 0) return(NULL)

  per_sim <- joined %>%
    group_by(scenario_label, date) %>%
    summarise(
      mae_persim      = mean(abs(true_rt - median_rt), na.rm = TRUE),
      coverage_persim = mean(true_rt >= ci_lower & true_rt <= ci_upper, na.rm = TRUE),
      n_sims          = n(),
      .groups = "drop"
    )

  mean_based <- joined %>%
    group_by(scenario_label, date) %>%
    summarise(
      mean_true  = mean(true_rt,   na.rm = TRUE),
      mean_est   = mean(median_rt, na.rm = TRUE),
      mean_ci_lo = mean(ci_lower,  na.rm = TRUE),
      mean_ci_hi = mean(ci_upper,  na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      mae_mean      = abs(mean_true - mean_est),
      coverage_mean = as.integer(mean_true >= mean_ci_lo & mean_true <= mean_ci_hi)
    )

  list(per_sim = per_sim, mean_based = mean_based)
}

collect_metrics <- function(model_type, transition, day_min, day_max) {
  ps_all <- list(); mb_all <- list()
  for (R0_val in R0_VALUES) {
    cat("    R0 =", R0_val, "... ")
    true_rt <- load_true_rt(model_type, R0_val, transition)
    if (is.null(true_rt)) { cat("missing ABM\n"); next }
    scenarios <- bind_rows(
      load_baseline(model_type, R0_val, transition),
      load_misspec( model_type, R0_val, transition)
    )
    if (is.null(scenarios) || nrow(scenarios) == 0) { cat("missing scenarios\n"); next }
    m <- compute_metrics(scenarios, true_rt, day_min, day_max)
    if (is.null(m)) { cat("no overlap\n"); next }
    cat(nrow(m$per_sim), "day-scenario rows\n")
    ps_all[[as.character(R0_val)]] <- m$per_sim    %>% mutate(R0 = R0_val)
    mb_all[[as.character(R0_val)]] <- m$mean_based %>% mutate(R0 = R0_val)
  }
  list(per_sim = bind_rows(ps_all), mean_based = bind_rows(mb_all))
}

# Figures
make_4panel_ggplot <- function(df, y_col, y_label, main_title, subtitle, y_limits = NULL) {
  if (is.null(df) || nrow(df) == 0) return(NULL)

  df$scenario_label <- factor(df$scenario_label, levels = names(COLORS))
  facet_labeller <- as_labeller(function(x) paste0("R[0] == ", x), label_parsed)

  ggplot(df, aes(x = date, y = .data[[y_col]], color = scenario_label, linetype = scenario_label)) +
    geom_line(linewidth = 1.1, na.rm = TRUE) +
    facet_wrap(~ R0, ncol = 2, scales = "fixed", labeller = facet_labeller) +
    scale_color_manual(values = COLORS, name = NULL, drop = FALSE) +
    scale_linetype_manual(values = LINETYPES, name = NULL, drop = FALSE) +
    { if (!is.null(y_limits)) coord_cartesian(ylim = y_limits) } +
    labs(title = main_title, subtitle = subtitle, x = "Day", y = y_label) +
    paper_theme() +
    guides(
      color    = guide_legend(nrow = 2, byrow = TRUE),
      linetype = guide_legend(nrow = 2, byrow = TRUE)
    )
}

save_plot <- function(fig_gg, filename) {
  if (is.null(fig_gg)) return(invisible(NULL))
  base    <- sub("\\.pdf$", "", filename)
  pdf_path <- file.path(OUT_DIR, paste0(base, ".pdf"))
  ggsave(pdf_path, fig_gg, width = 12, height = 8, device = cairo_pdf)
  ggsave(file.path(OUT_DIR, paste0(base, ".png")), fig_gg, width = 12, height = 8, dpi = 300)
  cat("  Saved:", basename(pdf_path), "and .png\n")
}

# Main
run_all <- function() {
  if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

  all_results <- list()
  dr <- DAY_RANGE

  for (mt in MODEL_TYPES) {
    for (tr in TRANSITIONS) {
      tr_nice <- gsub("susceptible_to_exposed", "S→E", gsub("exposed_to_infected", "E→I", tr))
      mt_nice <- tools::toTitleCase(mt)
      key <- paste0(mt, "|", tr)
      tag <- paste0(mt, "_", tr)
      sub <- paste0(mt_nice, " model, ", tr_nice, " transition")

      cat("\n══ ", mt, " / ", tr, " ══\n", sep = "")
      m <- collect_metrics(mt, tr, dr[1], dr[2])
      all_results[[key]] <- m

      ps <- m$per_sim
      mb <- m$mean_based

      save_plot(make_4panel_ggplot(ps, "mae_persim", "MAE", "MAE per day", sub),
               paste0("mae_persim_", tag, ".pdf"))
      save_plot(make_4panel_ggplot(ps, "coverage_persim", "Coverage (proportion)",
                                   "CI coverage per day", sub, y_limits = c(0, 1)),
               paste0("coverage_persim_", tag, ".pdf"))
      save_plot(make_4panel_ggplot(mb, "mae_mean", "MAE of ensemble means",
                                   "MAE per day (ensemble means)", sub),
               paste0("mae_mean_", tag, ".pdf"))
      save_plot(make_4panel_ggplot(mb, "coverage_mean", "Coverage (0 or 1)",
                                   "CI coverage per day (ensemble means)", sub, y_limits = c(0, 1)),
               paste0("coverage_mean_", tag, ".pdf"))
    }
  }

  # Summary table
  cat("\n══ Building summary table ══\n")
  ps_rows <- list(); mb_rows <- list()
  for (key in names(all_results)) {
    parts <- strsplit(key, "\\|")[[1]]
    res <- all_results[[key]]
    if (!is.null(res$per_sim) && nrow(res$per_sim) > 0)
      ps_rows[[key]] <- res$per_sim %>% mutate(model = parts[1], transition = parts[2])
    if (!is.null(res$mean_based) && nrow(res$mean_based) > 0)
      mb_rows[[key]] <- res$mean_based %>% mutate(model = parts[1], transition = parts[2])
  }

  ps_summary <- bind_rows(ps_rows) %>%
    group_by(model, transition, R0, scenario_label) %>%
    summarise(MAE_persim = round(mean(mae_persim, na.rm = TRUE), 4),
             Coverage_persim = round(mean(coverage_persim, na.rm = TRUE), 4),
             n_days = n(), .groups = "drop")

  mb_summary <- bind_rows(mb_rows) %>%
    group_by(model, transition, R0, scenario_label) %>%
    summarise(MAE_mean = round(mean(mae_mean, na.rm = TRUE), 4),
             Coverage_mean = round(mean(coverage_mean, na.rm = TRUE), 4), .groups = "drop")

  summary_tbl <- ps_summary %>%
    left_join(mb_summary, by = c("model", "transition", "R0", "scenario_label")) %>%
    arrange(model, transition, R0, scenario_label)

  out_csv <- file.path(OUT_DIR, "mae_coverage_summary.csv")
  write_csv(summary_tbl, out_csv)
  cat("Summary table saved:", out_csv, "\n")
  print(summary_tbl, n = 32)

  cat("\nDone. All outputs in:", OUT_DIR, "\n")
  invisible(all_results)
}

if (sys.nframe() == 0) run_all()

# Interactive use:
#   source("R/mae_coverage_analysis.R")
#   run_all()
