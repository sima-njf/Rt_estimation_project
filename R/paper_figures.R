# Figures of the paper that show estimation results:
#   - Rt over time without reporting delays (main text Figs 6-7, Additional
#     file 1 Figs S2-S3): make_no_delay_figures()
#   - effect of reporting delays and of waiting before estimating (main text
#     Fig 8, Additional file 1 Figs S4-S6): make_delay_figures()
#
# Usage: Rscript -e 'source("R/paper_figures.R"); make_all_figures()'
# Results are read from RECHECK_BASE (default "output") and the figures are
# written to <RECHECK_BASE>/paper_figures.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
})

SCRATCH_DIR <- Sys.getenv("RECHECK_BASE", "output")
NTAG        <- Sys.getenv("RECHECK_NTAG", "n_1e+06_nsim_1000")   # tag in the simulation file names
OUT_DIR     <- file.path(SCRATCH_DIR, "paper_figures")

BASELINE_DIR <- file.path(SCRATCH_DIR, "cori_wallinga_results")
MISSPEC_DIR  <- file.path(SCRATCH_DIR, "complete_misspec_results")
ABM_DIR      <- file.path(SCRATCH_DIR, "saved_data")
NOWCAST_DIR  <- file.path(SCRATCH_DIR, "nowcast_results_nsim1000")

R0_VALUES   <- c(1.5, 2.0, 3.0, 5.0)
MODEL_TYPES <- c("full", "partial")
TRANSITIONS <- c("susceptible_to_exposed", "exposed_to_infected")
DATE_MIN    <- 15   # days shown in the Rt-over-time figures
DATE_MAX    <- 75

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
      panel.spacing    = unit(1, "lines"),
      legend.position  = "bottom",
      legend.text      = element_text(size = base_size - 2),
      legend.title     = element_text(size = base_size - 2),
      legend.key.width = unit(1.6, "lines")
    )
}

# ---- Rt over time, no reporting delay ----------------------------------------

SERIES_LEVELS <- c("ABM (True Rt)",
                   "Cori: Real Data", "Wallinga-Teunis: Real Data",
                   "Cori: 70% Reporting", "Wallinga-Teunis: 70% Reporting")
SERIES_COLORS <- c(
  "ABM (True Rt)"                  = "#1A1A1A",
  "Cori: Real Data"                = "#C0392B",
  "Wallinga-Teunis: Real Data"     = "#1F6FB2",
  "Cori: 70% Reporting"            = "#F1C40F",
  "Wallinga-Teunis: 70% Reporting" = "#8E44AD"
)
SERIES_LINETYPES <- c(
  "ABM (True Rt)"                  = "solid",
  "Cori: Real Data"                = "solid",
  "Wallinga-Teunis: Real Data"     = "solid",
  "Cori: 70% Reporting"            = "dotted",
  "Wallinga-Teunis: 70% Reporting" = "dotted"
)

safe_load <- function(f, ...) tryCatch(f(...), error = function(e) NULL)

# EpiEstim labels each 7-day window by its first position, t_start. Position p
# is calendar day p - 1, so the middle day of the window is t_start + 2; the
# estimates are plotted (and compared with the true Rt) at that day.
EST_DATE_SHIFT <- 2L

load_baseline <- function(model_type, R0_val, transition) {
  fp <- file.path(BASELINE_DIR, paste0(model_type, "_R0_", R0_val, "_", transition, ".csv"))
  if (!file.exists(fp)) return(NULL)
  read_csv(fp, show_col_types = FALSE) %>%
    mutate(date = date + EST_DATE_SHIFT, scenario = "Real Data")
}

load_misspec <- function(model_type, R0_val, transition) {
  fp <- file.path(MISSPEC_DIR, paste0("misspec_results_", model_type, "_R0_", R0_val, "_", transition, ".csv"))
  if (!file.exists(fp)) return(NULL)
  read_csv(fp, show_col_types = FALSE) %>%
    mutate(date = date + EST_DATE_SHIFT, scenario = "70% Reporting")
}

# True Rt summarised across simulations. For the E->I series it is indexed by
# the day agents became infectious (build_true_rt_onset.R).
load_abm <- function(model_type, R0_val, transition) {
  suffix <- if (transition == "exposed_to_infected") "_rt_ci_onset.rds" else "_rt_ci.rds"
  fp <- file.path(ABM_DIR, paste0(model_type, "_R0_", R0_val, "_", NTAG, suffix))
  if (!file.exists(fp)) return(NULL)
  d <- readRDS(fp)
  if ("source_exposure_date" %in% names(d)) d <- rename(d, date = source_exposure_date)
  d
}

# Median estimate and the 2.5-97.5 percentile band of the point estimates
# across simulations, for each method, reporting scenario and day.
build_no_delay_data <- function(model_type, transition) {
  rows <- list()
  for (R0_val in R0_VALUES) {
    baseline <- safe_load(load_baseline, model_type, R0_val, transition)
    misspec  <- safe_load(load_misspec,  model_type, R0_val, transition)
    abm      <- safe_load(load_abm,      model_type, R0_val, transition)

    cw <- bind_rows(baseline, misspec)
    if (!is.null(cw) && nrow(cw) > 0) {
      s <- cw %>%
        filter(date >= DATE_MIN, date <= DATE_MAX) %>%
        group_by(method, date, scenario) %>%
        summarise(
          mean_rt  = mean(median_rt, na.rm = TRUE),
          ci_lower = quantile(median_rt, 0.025, na.rm = TRUE),
          ci_upper = quantile(median_rt, 0.975, na.rm = TRUE),
          .groups  = "drop"
        ) %>%
        mutate(R0 = R0_val, series = paste0(method, ": ", scenario)) %>%
        select(date, mean_rt, ci_lower, ci_upper, R0, series)
      rows[[paste0("cw_", R0_val)]] <- s
    }

    if (!is.null(abm)) {
      a <- abm %>%
        filter(date >= DATE_MIN, date <= DATE_MAX) %>%
        transmute(date, mean_rt, ci_lower, ci_upper, R0 = R0_val, series = "ABM (True Rt)")
      rows[[paste0("abm_", R0_val)]] <- a
    }
  }

  df <- bind_rows(rows)
  if (nrow(df) == 0) return(df)

  present <- SERIES_LEVELS[SERIES_LEVELS %in% unique(df$series)]
  df$series <- factor(df$series, levels = present)
  attr(df, "present") <- present
  df
}

make_no_delay_figure <- function(model_type, transition) {
  df <- build_no_delay_data(model_type, transition)
  if (nrow(df) == 0) {
    cat("  No data for", model_type, transition, "- skipping\n")
    return(invisible(NULL))
  }
  present <- attr(df, "present")

  facet_labeller <- as_labeller(function(x) paste0("R[0] == ", x), label_parsed)
  trans_label <- transition
  trans_label <- gsub("susceptible_to_exposed", "S → E", trans_label)
  trans_label <- gsub("exposed_to_infected",    "E → I", trans_label)
  model_label <- tools::toTitleCase(model_type)

  cols <- SERIES_COLORS[present]
  ltys <- SERIES_LINETYPES[present]

  p <- ggplot(df, aes(x = date)) +
    geom_ribbon(
      aes(ymin = ci_lower, ymax = ci_upper, fill = series),
      alpha = 0.12, color = NA
    ) +
    geom_line(
      aes(y = mean_rt, color = series, linetype = series),
      linewidth = 0.85
    ) +
    geom_hline(
      data = data.frame(R0 = R0_VALUES),
      aes(yintercept = R0),
      linetype = "dashed", color = "grey40", linewidth = 0.4,
      inherit.aes = FALSE
    ) +
    facet_wrap(~ R0, ncol = 2, scales = "free_y", labeller = facet_labeller) +
    scale_color_manual(values = cols, name = NULL) +
    scale_fill_manual(values = cols, name = NULL) +
    scale_linetype_manual(values = ltys, name = NULL) +
    scale_x_continuous(limits = c(0, 75), breaks = seq(0, 75, 25),
                       expand = expansion(mult = c(0.01, 0.02))) +
    labs(
      title    = "Estimating Rt: no delay",
      subtitle = paste0(model_label, " model, ", trans_label, " transition"),
      x = "Day",
      y = expression(R[t])
    ) +
    paper_theme() +
    theme(panel.grid.major = element_line(color = "grey90", linewidth = 0.3)) +
    guides(
      color    = guide_legend(nrow = 2, byrow = TRUE),
      fill     = guide_legend(nrow = 2, byrow = TRUE),
      linetype = guide_legend(nrow = 2, byrow = TRUE)
    )

  base <- file.path(OUT_DIR, paste0("reproduction_number_no_delay_", model_type, "_", transition))
  ggsave(paste0(base, ".pdf"), p, width = 10, height = 8, device = cairo_pdf)
  ggsave(paste0(base, ".png"), p, width = 10, height = 8, dpi = 300)
  cat("  Saved:", basename(paste0(base, ".pdf")), "and .png\n")

  invisible(p)
}

make_no_delay_figures <- function() {
  cat("\nRt over time without reporting delays\n")
  for (mt in MODEL_TYPES) {
    for (tr in TRANSITIONS) {
      make_no_delay_figure(mt, tr)
    }
  }
}

# ---- Reporting delays and waiting ---------------------------------------------
# Each ridge is the distribution, over the simulations, of the estimate for a
# 7-day window ending on a target day divided by the true Rt on that day.

DELAY_R0_VALUES <- c(1.5, 3, 5)
DELAY_SCENARIOS <- c("none", "gamma_m2", "gamma_m3_5", "gamma_m7")
DELAY_LABELS    <- c(none = "No delay", gamma_m2 = "Mean delay 2 d",
                     gamma_m3_5 = "Mean delay 3.5 d", gamma_m7 = "Mean delay 7 d")
TARGET_DAYS     <- c(20L, 30L, 40L, 50L, 60L)
WAITS           <- c(0L, 7L, 14L)   # days between the target day and the day the estimate is made
RIDGE_LIN_MAX   <- 4                # right end of the ratio axis; longer tails are cut at the panel edge
TINY_N          <- 10L              # groups with fewer simulations are drawn as points

# One colour per wait, shared by both methods.
WAIT_FILL   <- c("0" = "#eb6834", "7" = "#2a78d6", "14" = "#1baf7a")
WAIT_LINE   <- c("0" = "#b3461a", "7" = "#1a55a0", "14" = "#0e7d55")
LAG_KEYS    <- paste0(rep(c("Cori", "Wallinga-Teunis"), each = length(WAITS)), ".", WAITS)
FILL_COLORS <- setNames(WAIT_FILL[as.character(rep(WAITS, 2))], LAG_KEYS)
LINE_COLORS <- setNames(WAIT_LINE[as.character(rep(WAITS, 2))], LAG_KEYS)

# Day on which depletion of susceptibles starts to matter: the first day on
# which 10% of the population has been infected (S/N <= 0.9), median over
# simulations. Simulations that never reach it count as later than any day.
# At R0 = 1.5 this day is after day 150, so it is read from the same
# epidemics run for 250 days (DEPLETION_BASE; same seeds, same first 150 days).
DEPLETION_FRAC <- 0.10
DEPL_FILL      <- "#f4e6d0"
DEPLETION_BASE <- Sys.getenv("DEPLETION_BASE", "")
.depl_cache    <- new.env()

depletion_onset_days <- function(model_type) {
  key <- paste(SCRATCH_DIR, NTAG, model_type, DEPLETION_BASE)
  if (!is.null(.depl_cache[[key]])) return(.depl_cache[[key]])
  abm_dir <- if (nzchar(DEPLETION_BASE)) file.path(DEPLETION_BASE, "saved_data") else ABM_DIR
  rows <- lapply(R0_VALUES, function(R0_val) {
    stem <- file.path(abm_dir, paste0(model_type, "_R0_", R0_val, "_", NTAG))
    if (!file.exists(paste0(stem, "_total_hist.rds"))) return(NULL)
    N <- readRDS(paste0(stem, "_metadata.rds"))$n
    d <- readRDS(paste0(stem, "_total_hist.rds")) %>%
      dplyr::filter(state == "Susceptible") %>%
      dplyr::group_by(sim_num) %>% dplyr::arrange(date, .by_group = TRUE) %>%
      dplyr::summarise(d = date[which(counts / N <= 1 - DEPLETION_FRAC)[1]], .groups = "drop")
    v <- ifelse(is.na(d$d), Inf, d$d); med <- stats::median(v)
    data.frame(R0_value = R0_val, d10 = if (is.finite(med)) med else NA_real_)
  })
  out <- dplyr::bind_rows(rows)
  assign(key, out, envir = .depl_cache)
  out
}

# Ratio of estimate to true Rt for every simulation, target day, wait and
# delay scenario.
load_delay_ratios <- function(model_type, transition) {
  rows <- list()
  for (R0_val in DELAY_R0_VALUES) {
    fp <- file.path(NOWCAST_DIR, sprintf("nowcast_%s_R0_%s_%s.rds",
                                         model_type, format(R0_val, trim = TRUE), transition))
    if (!file.exists(fp)) next
    # T_today and days_back count positions in the series (position = day + 1);
    # t_end is the calendar day the window ends on.
    rows[[as.character(R0_val)]] <- readRDS(fp) %>%
      dplyr::mutate(t_end = T_today - days_back - 1L) %>%
      dplyr::filter(days_back %in% WAITS,
                    t_end %in% TARGET_DAYS,
                    delay_scenario %in% DELAY_SCENARIOS,
                    !is.na(rt_true), rt_true > 0, is.finite(rt), rt > 0) %>%
      dplyr::transmute(method, delay_scenario, days_back, t_end, sim_id,
                       ratio = rt / rt_true, R0_value = R0_val)
  }
  df <- dplyr::bind_rows(rows)
  if (nrow(df) == 0) return(df)
  df %>%
    dplyr::mutate(
      method_lag  = factor(paste0(method, ".", days_back), levels = LAG_KEYS),
      delay_label = factor(DELAY_LABELS[delay_scenario], levels = unname(DELAY_LABELS))
    )
}

# Density of each ridge, with its own bandwidth (a single shared bandwidth
# blurs the narrow ridges near 0 and under-smooths the wide ones).
ridge_densities <- function(d) {
  d %>%
    dplyr::filter(n_grp >= TINY_N) %>%
    dplyr::group_by(R0_value, delay_label, ypos, method_lag) %>%
    dplyr::group_modify(function(g, k) {
      r  <- g$ratio
      m  <- stats::median(r)
      bw <- stats::bw.nrd0(r)
      if (!is.finite(bw) || bw <= 0) bw <- max(0.01, 0.02 * m)
      de <- stats::density(r, bw = bw, n = 512, from = max(0, min(r) - 3 * bw), to = max(r) + 3 * bw)
      h  <- de$y / max(de$y) * 0.9
      keep <- h >= 0.01 * 0.9          # drop the long flat tails
      tibble::tibble(x = de$x[keep], height = h[keep], med = m)
    }) %>%
    dplyr::ungroup()
}

delay_theme <- function() {
  theme_bw(base_size = 8) +
    theme(
      plot.title       = element_text(face = "bold", size = 9, hjust = 0, margin = margin(b = 3)),
      axis.title       = element_text(size = 8),
      axis.text        = element_text(size = 6.5, color = "grey20"),
      strip.background = element_rect(fill = "grey92", color = NA),
      strip.text       = element_text(face = "bold", size = 7, margin = margin(2, 2, 2, 2)),
      strip.text.y     = element_text(angle = 0, size = 6.5),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.25),
      panel.grid.minor.y = element_blank(),
      panel.border     = element_rect(color = "grey40", linewidth = 0.3),
      panel.spacing    = unit(0.35, "lines"),
      axis.ticks       = element_line(linewidth = 0.25),
      legend.position  = "bottom",
      legend.text      = element_text(size = 7.5),
      legend.key.size  = unit(0.75, "lines"),
      plot.tag         = element_text(face = "bold", size = 10),
      plot.margin      = margin(4, 4, 4, 4)
    )
}

# Ridge plot for one method: rows are R0 values, columns are delay scenarios,
# and within a panel target days run from day 20 (top) to day 60 (bottom).
plot_delay_ridges <- function(df, method, show_x, depl) {
  ts <- 0.6   # text and line scaling for a figure printed about 7 in wide
  lw <- 0.6
  keys <- paste0(method, ".", WAITS)
  ypos_of <- function(day) match(day, rev(TARGET_DAYS))
  d <- df %>%
    dplyr::filter(method == !!method) %>%
    dplyr::mutate(method_lag = factor(as.character(method_lag), levels = keys),
                  ypos = ypos_of(t_end)) %>%
    dplyr::filter(!is.na(ypos)) %>%
    dplyr::add_count(R0_value, delay_label, ypos, method_lag, name = "n_grp")
  if (method == "Cori") {
    # Without a delay, Cori gives the same estimate whatever the wait.
    lv  <- levels(d$delay_label); lv2 <- lv
    lv2[lv == DELAY_LABELS[["none"]]] <- paste0(DELAY_LABELS[["none"]], "\n(all waits identical)")
    d$delay_label <- factor(lv2[match(as.character(d$delay_label), lv)], levels = lv2)
  }
  dens <- ridge_densities(d)
  meds <- dens %>% dplyr::distinct(R0_value, delay_label, ypos, method_lag, med) %>%
    dplyr::left_join(dens %>% dplyr::group_by(R0_value, delay_label, ypos, method_lag) %>%
                       dplyr::summarise(hx = list(x), hh = list(height), .groups = "drop"),
                     by = c("R0_value", "delay_label", "ypos", "method_lag")) %>%
    dplyr::mutate(h_med = mapply(function(x, h, m) stats::approx(x, h, m, rule = 2)$y, hx, hh, med)) %>%
    dplyr::select(-hx, -hh)
  r0_labeller <- as_labeller(function(x) {
    dd <- depl$d10[match(as.numeric(x), depl$R0_value)]
    ifelse(is.na(dd), paste0("R₀ = ", x, "\nno depletion\nin the run"),
           paste0("R₀ = ", x, "\ndepletion\nfrom day ", dd))
  })
  # Shade the target days on or after the depletion day.
  shade <- depl %>%
    dplyr::filter(R0_value %in% unique(d$R0_value)) %>%
    dplyr::mutate(first_row = vapply(d10, function(v) { r <- TARGET_DAYS[TARGET_DAYS >= v]; if (length(r)) min(r) else NA_real_ }, numeric(1)),
                  ymax = ifelse(is.na(first_row), NA_real_,
                                ifelse(first_row == min(TARGET_DAYS), Inf, ypos_of(first_row) + 0.95))) %>%
    dplyr::filter(!is.na(ymax))
  tiny <- dplyr::filter(d, n_grp < TINY_N)
  wl <- c("Nowcast (no wait)", "1-week wait", "2-week wait")

  ggplot() +
    {if (nrow(shade)) geom_rect(data = shade, aes(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = ymax),
                                fill = DEPL_FILL, alpha = 0.8)} +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey35", linewidth = 0.6 * lw) +
    ggridges::geom_ridgeline(data = dens, aes(x = x, y = ypos, height = height, fill = method_lag, color = method_lag,
                                              group = interaction(ypos, method_lag)),
                             alpha = 0.75, linewidth = 0.5 * lw, min_height = -1) +
    geom_segment(data = meds, aes(x = med, xend = med, y = ypos, yend = ypos + h_med, color = method_lag),
                 linewidth = 0.6 * lw, show.legend = FALSE) +
    {if (nrow(tiny)) geom_point(data = tiny, aes(x = ratio, y = ypos + 0.15, fill = method_lag),
                                shape = 21, size = 2.6 * ts, stroke = 0.5 * lw, color = "grey15", show.legend = FALSE)} +
    facet_grid(R0_value ~ delay_label, labeller = labeller(R0_value = r0_labeller)) +
    scale_fill_manual(values = FILL_COLORS[keys], breaks = keys, labels = wl, name = NULL, drop = FALSE) +
    scale_color_manual(values = LINE_COLORS[keys], breaks = keys, labels = wl, name = NULL, drop = FALSE) +
    scale_x_continuous(breaks = seq(0, RIDGE_LIN_MAX, 1),
                       minor_breaks = seq(0, RIDGE_LIN_MAX, 0.5),
                       labels = function(x) ifelse(x == round(x), as.character(x), formatC(x, format = "f", digits = 1))) +
    scale_y_continuous(breaks = seq_along(TARGET_DAYS), labels = paste("Day", rev(TARGET_DAYS)),
                       expand = expansion(add = c(0.3, 0.2))) +
    coord_cartesian(xlim = c(0, RIDGE_LIN_MAX), ylim = c(0.7, length(TARGET_DAYS) + 1)) +
    labs(title = c("Cori" = "Cori", "Wallinga-Teunis" = "Wallinga–Teunis")[[method]],
         x = if (show_x) "Estimate ÷ true Rt  (1 = correct)" else NULL,
         y = "Day being estimated") +
    delay_theme() +
    theme(panel.grid.minor.x = element_line(color = "grey94", linewidth = 0.2))
}

# One figure per contact model and incidence series: (A) Cori, (B) Wallinga-Teunis.
make_delay_figures <- function(out_dir = OUT_DIR) {
  cat("\nReporting delays and waiting\n")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  tr_tag <- c(susceptible_to_exposed = "SE", exposed_to_infected = "EI")
  for (mt in MODEL_TYPES) for (tr in TRANSITIONS) {
    df <- load_delay_ratios(mt, tr)
    if (!nrow(df)) { cat("  No delay results for", mt, tr, "- skipping\n"); next }
    depl <- depletion_onset_days(mt)
    pc <- plot_delay_ridges(df, "Cori", FALSE, depl)
    pw <- plot_delay_ridges(df, "Wallinga-Teunis", TRUE, depl)
    p  <- patchwork::wrap_plots(pc, pw, ncol = 1, guides = "collect") +
      patchwork::plot_annotation(tag_levels = "A", theme = theme(legend.position = "bottom"))
    stem <- file.path(out_dir, sprintf("fig_delay_ridges_%s_%s", mt, tr_tag[[tr]]))
    ggsave(paste0(stem, ".pdf"), p, width = 7.2, height = 9.6, device = cairo_pdf)
    ggsave(paste0(stem, ".png"), p, width = 7.2, height = 9.6, dpi = 600)
    cat("  Saved:", basename(stem), ".pdf and .png\n")
  }
  invisible(NULL)
}

make_all_figures <- function() {
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  make_no_delay_figures()
  make_delay_figures()
}

if (sys.nframe() == 0) make_all_figures()
