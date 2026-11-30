# Functions shared by the analysis scripts: the reporting-delay distribution
# and reporting triangle, Cori and Wallinga-Teunis on a (possibly incomplete)
# series, the true Rt aligned with the incidence series, and Monte Carlo
# intervals for Wallinga-Teunis.

suppressPackageStartupMessages({
  library(dplyr)
  library(EpiEstim)
})

# ---- Reporting delays ----------------------------------------------------------

# Gamma reporting delay rounded to whole days and restricted to 0..delay_max,
# with the probabilities rescaled to sum to one (the same as redrawing longer
# delays). Returns the probabilities of delays 0, 1, ..., delay_max.
delay_pmf_gamma <- function(mean_delay = 4, sd_delay = 2, delay_max = 21L) {
  shape <- (mean_delay / sd_delay)^2
  rate  <- mean_delay / sd_delay^2
  d <- 0:delay_max
  p <- pgamma(d + 0.5, shape, rate) - pgamma(pmax(d - 0.5, 0), shape, rate)
  p[1] <- pgamma(0.5, shape, rate)
  p / sum(p)
}

# Mean, SD, share reported on the same day and longest delay of a delay distribution.
delay_pmf_summary <- function(pmf) {
  d <- seq_along(pmf) - 1L
  m <- sum(d * pmf)
  c(mean = m,
    sd   = sqrt(sum((d - m)^2 * pmf)),
    p_same_day = pmf[1],
    max_delay  = max(d[pmf > 0]))
}

# Gives each case one reporting delay: tri[t, d + 1] is the number of cases
# that occurred on day t and are reported d days later. The triangle is built
# once per simulation, so the data seen on a later day always contain the data
# seen earlier, as in a real surveillance system.
build_reporting_triangle <- function(incidence, pmf = delay_pmf_gamma()) {
  stopifnot(all(incidence >= 0), abs(sum(pmf) - 1) < 1e-8)
  n <- length(incidence)
  K <- length(pmf) - 1L
  tri <- matrix(0L, nrow = n, ncol = K + 1L)
  for (t in seq_len(n)) {
    if (incidence[t] > 0) {
      tri[t, ] <- as.integer(stats::rmultinom(1, size = incidence[t], prob = pmf))
    }
  }
  attr(tri, "pmf") <- pmf
  tri
}

# Cases by occurrence day as seen on day T_obs: a case from day t with delay d
# is visible once t + d <= T_obs.
snapshot_incidence <- function(tri, T_obs) {
  K <- ncol(tri) - 1L
  T_obs <- min(T_obs, nrow(tri))
  vapply(seq_len(T_obs), function(t) {
    dmax <- min(K, T_obs - t)
    sum(tri[t, seq_len(dmax + 1L)])
  }, numeric(1))
}

# Snapshot days in each phase of an epidemic (early growth, late growth, peak,
# decline), plus optional fixed days. Used for the illustration figure.
choose_snapshots <- function(incidence, fixed = c(15, 30, 60, 100)) {
  n    <- length(incidence)
  tot  <- sum(incidence)
  if (tot == 0) return(NULL)
  cum  <- cumsum(incidence) / tot
  peak <- which.max(incidence)

  phase <- c(
    early_growth = which(cum >= 0.05)[1],
    late_growth  = max(2L, round(peak * 0.75)),
    peak         = peak,
    decline      = which(cum >= 0.90)[1]
  )

  # paste0("day_", numeric(0)) is "day_", not an empty vector, hence the check.
  fixed_named <- if (length(fixed)) setNames(fixed, paste0("day_", fixed)) else NULL
  out <- c(fixed_named, phase)
  out <- out[!is.na(out) & out >= 15 & out <= n]
  out[!duplicated(out)]
}

# ---- True Rt -----------------------------------------------------------------

# Renewal-equation Rt computed from the true incidence. It is stored with the
# delay results for reference only; it is not used as the true Rt.
true_instantaneous <- function(incidence, mean_gi, sd_gi) {
  w <- EpiEstim::discr_si(seq_len(min(length(incidence), 60L)), mean_gi, sd_gi)
  n <- length(incidence)
  vapply(seq_len(n), function(t) {
    s <- seq_len(min(t - 1L, length(w)))
    if (length(s) == 0) return(NA_real_)
    den <- sum(incidence[t - s] * w[s])
    if (den <= 0) NA_real_ else incidence[t] / den
  }, numeric(1))
}

# True Rt by onset of infectiousness. truth_case groups agents by the day they
# were infected; agents who become infectious on day u were infected on day
# u - k with probability pi(k) (geometric latent period with daily probability
# 1/4 in the model). The onset-day Rt is the average of the infection-day Rt of
# these cohorts, weighted by E(u - k) * pi(k). NA where no Rt is defined.
LATENT_P <- 1 / 4
truth_case_by_onset <- function(exposures, rt_exp, p_latent = LATENT_P, k_max = 60L) {
  n  <- length(exposures)
  pk <- p_latent * (1 - p_latent)^(seq_len(k_max) - 1)
  ok <- !is.na(rt_exp)
  e  <- ifelse(ok, exposures, 0)
  o  <- ifelse(ok, exposures * rt_exp, 0)
  vapply(seq_len(n), function(u) {
    k <- seq_len(min(k_max, u - 1L))
    if (!length(k)) return(NA_real_)
    den <- sum(e[u - k] * pk[k])
    if (den <= 0) NA_real_ else sum(o[u - k] * pk[k]) / den
  }, numeric(1))
}

# True Rt of one simulation by position in its incidence series (position =
# calendar day + 1). For the E->I series it is re-indexed by onset of
# infectiousness. Returns data.frame(t = position, rt_true).
abm_truth_by_position <- function(truth_sim, exposures, transition) {
  n      <- length(exposures)
  rt_exp <- rep(NA_real_, n)
  pos    <- truth_sim$t + 1L
  keep   <- pos >= 1 & pos <= n
  rt_exp[pos[keep]] <- truth_sim$rt_true[keep]
  rt <- if (transition == "exposed_to_infected") truth_case_by_onset(exposures, rt_exp) else rt_exp
  data.frame(t = seq_len(n), rt_true = rt)
}

# ---- Estimation -------------------------------------------------------------

# 95% interval for Wallinga-Teunis by Monte Carlo, as in
# EpiEstim::wallinga_teunis(n_sim = ...): each case is assigned an infector day
# s with probability proportional to w(t - s) * I(s). Drawing the assignments of
# all cases of a day at once (one multinomial draw per day) gives the same
# distribution and is much faster. The point estimate still comes from EpiEstim.
wt_ci_fast <- function(incid, t_start, t_end, si_mean, si_sd, n_sim = 100L,
                       probs = c(0.025, 0.975)) {
  T  <- length(incid)
  si <- EpiEstim::discr_si(seq(0, T - 1), si_mean, si_sd)   # as EpiEstim's parametric_si
  anc <- matrix(0, nrow = n_sim, ncol = T)                    # draws x infector day
  for (t in which(incid > 0)) {
    s <- seq_len(t)[si[t - seq_len(t) + 1] != 0]              # possible infector days
    if (!length(s)) next
    pr <- si[t - s + 1] * incid[s]
    if (!any(pr > 0)) next
    anc[, s] <- anc[, s] + t(stats::rmultinom(n_sim, incid[t], pr))
  }
  cs <- cbind(0, t(apply(anc, 1, cumsum)))                     # draws x (T + 1)
  vapply(seq_along(t_start), function(i) {
    den <- sum(incid[t_start[i]:t_end[i]])
    if (den == 0) return(c(NA_real_, NA_real_))
    stats::quantile((cs[, t_end[i] + 1] - cs[, t_start[i]]) / den, probs, names = FALSE)
  }, numeric(length(probs)))
}

# Cori and Wallinga-Teunis on one series (complete, or as seen on day T_obs)
# with 7-day windows. Each estimate is labelled by the first and last position
# of its window (t_start, t_end), the middle, and days_back = T_obs - t_end.
# With wt_n_sim = 0 no Wallinga-Teunis intervals are drawn (the point estimate
# does not depend on them, and the draws take most of the run time).
estimate_rt_snapshot <- function(obs_incidence, T_obs, si_mean, si_sd,
                                 window = 7L, run_wt = TRUE, wt_n_sim = 100L,
                                 wt_fast_ci = FALSE) {
  if (sum(obs_incidence) == 0 || length(obs_incidence) < window + 2L) return(NULL)

  n <- length(obs_incidence)
  t_start <- seq.int(2L, n - window + 1L)
  t_end   <- t_start + window - 1L
  if (length(t_start) < 1) return(NULL)

  out <- list()

  # Cori (instantaneous reproduction number)
  out$cori <- tryCatch({
    r <- EpiEstim::estimate_R(
      obs_incidence, method = "parametric_si",
      config = EpiEstim::make_config(mean_si = si_mean, std_si = si_sd,
                                     t_start = t_start, t_end = t_end)
    )$R
    data.frame(
      method    = "Cori",
      t_start   = r[["t_start"]],
      t_end     = r[["t_end"]],
      t_mid     = (r[["t_start"]] + r[["t_end"]]) / 2,
      rt        = r[["Median(R)"]],
      ci_lower  = r[["Quantile.0.025(R)"]],
      ci_upper  = r[["Quantile.0.975(R)"]],
      stringsAsFactors = FALSE
    )
  }, error = function(e) NULL)

  # Wallinga-Teunis (case reproduction number). It uses cases after the window,
  # so near the end of a series it is low even without a reporting delay.
  if (run_wt) {
    out$wt <- tryCatch({
      r <- EpiEstim::wallinga_teunis(
        incid = obs_incidence, method = "parametric_si",
        config = list(t_start = t_start, t_end = t_end,
                      mean_si = si_mean, std_si = si_sd,
                      n_sim = if (wt_fast_ci) 0L else wt_n_sim)
      )$R
      if (wt_fast_ci && wt_n_sim > 0) {
        q <- wt_ci_fast(obs_incidence, r[["t_start"]], r[["t_end"]], si_mean, si_sd, wt_n_sim)
        r[["Quantile.0.025(R)"]] <- q[1, ]; r[["Quantile.0.975(R)"]] <- q[2, ]
      }
      data.frame(
        method    = "Wallinga-Teunis",
        t_start   = r[["t_start"]],
        t_end     = r[["t_end"]],
        t_mid     = (r[["t_start"]] + r[["t_end"]]) / 2,
        rt        = r[["Mean(R)"]],
        ci_lower  = if (wt_n_sim > 0) r[["Quantile.0.025(R)"]] else NA_real_,
        ci_upper  = if (wt_n_sim > 0) r[["Quantile.0.975(R)"]] else NA_real_,
        stringsAsFactors = FALSE
      )
    }, error = function(e) NULL)
  }

  # Both methods get the same windows; check that their results line up.
  if (!is.null(out$cori) && !is.null(out$wt) &&
      !identical(out$cori$t_end, out$wt$t_end)) {
    warning("Cori/WT t_end mismatch at T_obs=", T_obs,
           " -- days_back alignment between methods is no longer guaranteed")
  }

  res <- dplyr::bind_rows(out)
  if (nrow(res) == 0) return(NULL)
  res$T_obs     <- T_obs
  res$days_back <- T_obs - res$t_end   # 0 = the snapshot day itself
  res
}
