#' Joint jackknife confidence intervals for a survival curve
#'
#' Computes Kaplan-Meier estimates at selected times with confidence intervals
#' whose standard errors and cross-time correlations come from the
#' leave-one-out (delete-1) jackknife instead of Greenwood's formula.
#'
#' @inheritParams simultaneous_ci
#' @param method How the jackknife standard errors are combined across times:
#'   * `"maxt"` (default): joint intervals using the `conf_level` quantile of
#'     `max |Z_j|`, with `Z` multivariate normal with the jackknife
#'     correlation matrix (found by Monte Carlo).
#'   * `"bonferroni"` or `"sidak"`: joint intervals with a multiplicity
#'     adjustment over `k = length(times)`.
#'   * `"none"`: ordinary pointwise intervals with jackknife standard errors.
#'
#' @return A data frame in the same format as [surv_ci()]; `std_error` is the
#'   jackknife standard error. The `"ci"` attribute has `interval`
#'   (`"simultaneous"`, or `"pointwise"` when `method = "none"`), `method`,
#'   `critical_value`, and `covariance` (the jackknife covariance matrix of
#'   the estimates across `times`).
#'
#' @details
#' Each observation is removed in turn and the Kaplan-Meier curve is
#' re-estimated, giving an `n` by `k` matrix of leave-one-out estimates. The
#' jackknife covariance is `(n - 1) / n` times the sum of cross-products of
#' their deviations from the column means. Intervals are centered on the
#' full-sample Kaplan-Meier estimate (no bias correction) and built on the
#' `conf_type` scale with the delta method.
#'
#' A leave-one-out sample whose largest time falls below a requested time
#' carries its last estimate forward. For the full sample, out-of-range times
#' are handled as in [surv_ci()]. With no censoring, the jackknife variance
#' equals `S(t) (1 - S(t)) / (n - 1)`.
#' Before the first observed failure, a zero-width `[1, 1]` interval can
#' understate uncertainty about population survival, especially in small samples.
#' When estimated survival is zero, the limits are `NA` and a warning is issued.
#'
#' The cost is `n` Kaplan-Meier fits, which is fast for samples up to a few
#' thousand.
#'
#' @examples
#' set.seed(1)
#' dat <- data.frame(time = rexp(60), status = rbinom(60, 1, 0.8))
#' jackknife_ci(dat, times = c(0.25, 0.5, 1), seed = 2026)
#' jackknife_ci(dat, times = c(0.25, 0.5, 1), method = "none")
#'
#' @export
jackknife_ci <- function(time, status = NULL, times, conf_level = 0.95,
                         method = c("maxt", "bonferroni", "sidak", "none"),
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

  n <- length(data$time)
  if (n < 2L) stop("jackknife_ci needs at least two observations", call. = FALSE)
  k <- length(times)

  estimate <- .km_point(data$time, data$status, times)$estimate
  loo <- matrix(
    vapply(seq_len(n), function(i) {
      .km_eval(data$time[-i], data$status[-i], times)$surv
    }, numeric(k)),
    nrow = n, ncol = k, byrow = TRUE
  )
  centered <- sweep(loo, 2L, colMeans(loo))
  jack_cov <- (n - 1) / n * crossprod(centered)
  se <- sqrt(pmax(diag(jack_cov), 0))
  se[is.na(estimate)] <- NA_real_

  zero <- !is.na(estimate) & estimate == 0
  valid <- !zero & is.finite(se) & se > 0 & .in_domain(estimate, conf_type)
  cov <- if (method == "maxt" && any(valid)) jack_cov[valid, valid, drop = FALSE] else NULL
  crit <- .joint_critical(method, conf_level, max(1L, k - sum(zero)), cov, n_sim, seed)
  bounds <- .ci_bounds(estimate, se, crit, conf_type)
  bounds$lower[zero] <- bounds$upper[zero] <- NA_real_
  .warn_missing_intervals(times, bounds$lower)

  dimnames(jack_cov) <- list(format(times), format(times))
  .ci_result(
    times, estimate, bounds$lower, bounds$upper,
    std_error = se,
    info = list(
      method = paste0("Kaplan-Meier with jackknife variance, ", method, " adjustment"),
      interval = if (method == "none") "pointwise" else "simultaneous",
      adjustment = method,
      conf_level = conf_level,
      conf_type = conf_type,
      critical_value = crit,
      covariance = jack_cov,
      n_times = k,
      n_sim = if (method == "maxt") n_sim else NA_integer_,
      n = n,
      n_events = sum(data$status)
    )
  )
}
