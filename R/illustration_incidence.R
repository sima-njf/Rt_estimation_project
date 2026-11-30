#!/usr/bin/env Rscript
# Illustration of right truncation (Fig 3): true daily incidence of one
# simulation (homogeneous mixing, R0 = 2, S->E) and the incidence visible on a
# given day under a reporting delay with mean 7 days. The shaded gap shows the
# cases that have occurred but have not been reported yet.

suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(EpiEstim)
})
CODE_DIR <- Sys.getenv("RT_CODE_DIR", "R")
source(file.path(CODE_DIR, "reporting_triangle.R"))

OUT_DIR <- file.path(Sys.getenv("RECHECK_BASE", "output"), "paper_figures")
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

MODEL <- "full"; R0 <- 2; TRANS <- "susceptible_to_exposed"
prep <- readRDS(sprintf(file.path(Sys.getenv("RECHECK_BASE", "output"), "prep_nsim1000", "prep_%s_R0_%s.rds"),
                        MODEL, format(R0, trim = TRUE)))
sim <- prep$sim_ids[1]
inc <- prep$incidence %>% filter(id == sim) %>% arrange(date) %>% pull(!!TRANS)

snaps <- choose_snapshots(inc, fixed = numeric(0))
# Snapshot day: day 74, the last day inside the plotted window (days 15-75),
# unless the decline phase starts earlier.
T_obs <- min(74L, snaps[["decline"]])

set.seed(2026)
pmf <- delay_pmf_gamma(7, 5.25)   # mean 7 days, CV 0.75
tri <- build_reporting_triangle(inc, pmf)

true_series     <- inc[seq_len(T_obs)]
observed_series <- snapshot_incidence(tri, T_obs)

df <- data.frame(
  day      = seq_len(T_obs),
  True     = true_series,
  Observed = observed_series
)
df$missing <- df$True - df$Observed

df_long <- df %>%
  tidyr::pivot_longer(c(True, Observed), names_to = "series", values_to = "incidence") %>%
  mutate(series = factor(series, levels = c("True", "Observed"),
                         labels = c("True incidence (occurrence date)",
                                    paste0("Observed as of day ", T_obs, " (7-day mean delay)"))))

series_colors <- setNames(c("#0b0b0b", "#eb6834"), levels(df_long$series))

p <- ggplot() +
  geom_ribbon(data = df, aes(x = day, ymin = Observed, ymax = True),
             fill = "#e34948", alpha = 0.18) +
  geom_line(data = df_long, aes(x = day, y = incidence, color = series), linewidth = 1.2) +
  annotate("text", x = T_obs - 10, y = max(df$True) * 0.55,
          label = "missing reports\n(occurred, not yet observed)",
          color = "#a83226", size = 4.5, hjust = 1, fontface = "italic") +
  scale_color_manual(values = series_colors, name = NULL) +
  labs(
    title    = "True vs. observed incidence",
    subtitle = sprintf("Full model, R0 = %s, S→E, snapshot day %d, delay ~ Gamma(mean 7d)",
                       format(R0, trim = TRUE), T_obs),
    x = "Day", y = "Daily incidence"
  ) +
  theme_bw(base_size = 15) +
  theme(
    plot.title       = element_text(face = "bold", size = 19, hjust = 0),
    plot.subtitle    = element_text(size = 13, color = "grey30", hjust = 0, margin = margin(b = 10)),
    axis.title       = element_text(size = 15),
    axis.text        = element_text(size = 12),
    panel.grid.minor = element_blank(),
    legend.position  = "bottom",
    legend.text      = element_text(size = 13)
  )

fp <- file.path(OUT_DIR, "illustration_true_vs_observed_incidence.pdf")
ggsave(fp, p, width = 10, height = 6.5, device = cairo_pdf)
ggsave(gsub("\\.pdf$", ".png", fp), p, width = 10, height = 6.5, dpi = 300)
cat("Saved:", fp, "and .png\n")
