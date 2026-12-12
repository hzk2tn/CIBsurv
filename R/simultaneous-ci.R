#' Simultaneous confidence intervals for a survival curve at selected times
#'
#' Computes Kaplan-Meier estimates at several times with confidence intervals
#' that hold jointly, so that all intervals cover the true survival
#' probabilities with probability at least (approximately) `conf_level`.
#'
#' @inheritParams surv_ci
#' @param method Multiplicity adjustment:
#'   * `"bonferroni"` (default): each interval uses level
#'     `1 - (1 - conf_level) / k`, where `k = length(times)`.
#'   * `"sidak"`: each interval uses level `conf_level^(1 / k)`. Slightly
#'     narrower than Bonferroni; exact under independence.
#'   * `"maxt"`: uses the `conf_level` quantile of `max |Z_j|`, where `Z` is
#'     multivariate normal with the asymptotic correlation of the
#'     Kaplan-Meier estimator across `times`. This accounts for the strong
#'     positive correlation between nearby times and is the least
#'     conservative of the three. The quantile is found by Monte Carlo.
#' @param n_sim Number of Monte Carlo draws for `method = "maxt"`.
#' @param seed Optional nonnegative integer. If supplied, the Monte Carlo step
#'   for `"maxt"` is run with `set.seed(seed)` and the caller's random number
#'   state is restored afterwards. If `NULL`, the current RNG stream is used,
#'   so `set.seed()` before the call also makes results reproducible.
#'   A supplied seed is not supported with the Box-Muller normal generator,
#'   whose cached state cannot be restored in R.
#'
#' @return A data frame in the same format as [surv_ci()]. The `"ci"`
#'   attribute has `interval = "simultaneous"`, the `method`, and the
#'   `critical_value` used for every time.
#'
#' @details
#' For `"maxt"`, the log Kaplan-Meier estimator has asymptotically independent
#' increments, so `Cov(log S(s), log S(t))` is estimated by the Greenwood sum
#' at `min(s, t)`. The implied correlation is the same on the plain, log and
#' log-log scales. Times whose interval is degenerate (before the first event)
#' or undefined are left out of the max.
#'
#' Tukey's HSD and similar pairwise-comparison procedures are designed for
#' comparing several group means, not for intervals on a single curve, so
#' they are not offered here.
#'
#' Out-of-range times are handled as in [surv_ci()].
#' Before the first observed failure, a zero-width `[1, 1]` interval can
#' understate uncertainty about population survival, especially in small samples.
#'
#' @examples
#' set.seed(1)
#' dat <- data.frame(time = rexp(80), status = rbinom(80, 1, 0.8))
#' tt <- c(0.25, 0.5, 1, 1.5)
#' simultaneous_ci(dat, times = tt)
#' simultaneous_ci(dat, times = tt, method = "maxt", seed = 2026)
#'
#' @export
simultaneous_ci <- function(time, status = NULL, times, conf_level = 0.95,
                            method = c("bonferroni", "sidak", "maxt"),
                            conf_type = c("log-log", "log", "plain"),
                            n_sim = 10000, seed = NULL) {
  method <- match.arg(method)
  conf_type <- match.arg(conf_type)
  data <- .surv_data(time, status)
  if (missing(times)) stop("times must be supplied", call. = FALSE)
  times <- .check_times(times)
  conf_level <- .check_conf_level(conf_level)
  n_sim <- .check_count(n_sim, "n_sim", 100L)
  .check_seed(seed)

  fit <- .km_point(data$time, data$status, times)
  valid <- is.finite(fit$se) & fit$se > 0 & .in_domain(fit$estimate, conf_type)
  cov <- NULL
  if (method == "maxt" && any(valid)) {
    v <- fit$var_log[valid]
    cov <- outer(v, v, pmin)
  }
  crit <- .joint_critical(method, conf_level, length(times), cov, n_sim, seed)
  bounds <- .ci_bounds(fit$estimate, fit$se, crit, conf_type)
  .warn_missing_intervals(times, bounds$lower)

  .ci_result(
    times, fit$estimate, bounds$lower, bounds$upper,
    std_error = fit$se,
    info = list(
      method = paste0("Kaplan-Meier with Greenwood variance, ", method, " adjustment"),
      interval = "simultaneous",
      adjustment = method,
      conf_level = conf_level,
      conf_type = conf_type,
      critical_value = crit,
      n_times = length(times),
      n_sim = if (method == "maxt") n_sim else NA_integer_,
      n = length(data$time),
      n_events = sum(data$status)
    )
  )
}
