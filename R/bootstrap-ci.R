#' Joint bootstrap confidence intervals for a survival curve
#'
#' Computes Kaplan-Meier estimates at selected times with simultaneous
#' confidence intervals from the nonparametric bootstrap, using the
#' bootstrap distribution of the maximum standardized deviation across times
#' (a "sup-t" or max-t bootstrap).
#'
#' @inheritParams surv_ci
#' @param B Number of bootstrap resamples (at least 10; 1000 or more is
#'   recommended).
#' @param seed Optional nonnegative integer. If supplied, resampling is run
#'   with `set.seed(seed)` and the caller's random number state is restored
#'   afterwards. If `NULL`, the current RNG stream is used, so `set.seed()`
#'   before the call also makes results reproducible.
#'   A supplied seed is not supported with the Box-Muller normal generator,
#'   whose cached state cannot be restored in R.
#'
#' @return A data frame in the same format as [surv_ci()]; `std_error` is the
#'   bootstrap standard deviation of the estimate. The `"ci"` attribute has
#'   `interval = "simultaneous"`, `critical_value` (the bootstrap max-t
#'   quantile), and `B`.
#'
#' @details
#' The `(time, status)` pairs are resampled with replacement `B` times and the
#' Kaplan-Meier curve is re-estimated at `times`. A resample whose largest
#' time is below a requested time carries its last estimate forward. On the
#' `conf_type` scale `g`, each replicate gives
#' `max_j |g(S*_j) - g(S_j)| / se_g_j`, where `se_g_j` is the bootstrap
#' standard deviation converted to that scale by the delta method. The
#' `conf_level` quantile `c` of this maximum gives intervals
#' `g^{-1}(g(S_j) +/- c * se_g_j)` that hold jointly.
#'
#' Times with zero bootstrap variability (for example, before the first
#' event) get a zero-width interval and are left out of the maximum. Before
#' the first observed failure, `[1, 1]` can understate uncertainty about
#' population survival, especially in small samples. When estimated survival
#' is zero, limits are `NA` and the point is excluded from the maximum.
#' If too
#' many replicates are 0 or 1 on the `"log"` or `"log-log"` scale, the
#' critical value is infinite and the intervals become `[0, 1]`, with a
#' warning; try `conf_type = "plain"` or a larger sample. Out-of-range times
#' are handled as in [surv_ci()].
#'
#' @examples
#' set.seed(1)
#' dat <- data.frame(time = rexp(60), status = rbinom(60, 1, 0.8))
#' bootstrap_ci(dat, times = c(0.25, 0.5, 1), B = 200, seed = 2026)
#'
#' @export
bootstrap_ci <- function(time, status = NULL, times, conf_level = 0.95,
                         conf_type = c("log-log", "log", "plain"),
                         B = 1000, seed = NULL) {
  conf_type <- match.arg(conf_type)
  data <- .surv_data(time, status)
  if (missing(times)) stop("times must be supplied", call. = FALSE)
  times <- .check_times(times)
  conf_level <- .check_conf_level(conf_level)
  B <- .check_count(B, "B", 10L)
  .check_seed(seed)

  n <- length(data$time)
  k <- length(times)
  estimate <- .km_point(data$time, data$status, times)$estimate

  boot <- .with_seed(seed, matrix(
    vapply(seq_len(B), function(b) {
      idx <- sample.int(n, n, replace = TRUE)
      .km_eval(data$time[idx], data$status[idx], times)$surv
    }, numeric(k)),
    nrow = B, ncol = k, byrow = TRUE
  ))
  se <- apply(boot, 2L, stats::sd)
  se[is.na(estimate)] <- NA_real_

  zero <- !is.na(estimate) & estimate == 0
  valid <- !zero & is.finite(se) & se > 0 & .in_domain(estimate, conf_type)
  crit <- stats::qnorm(1 - (1 - conf_level) / 2)
  if (any(valid)) {
    s <- estimate[valid]
    g_hat <- .g_fun(s, conf_type)
    se_g <- se[valid] * abs(.g_deriv(s, conf_type))
    g_boot <- .g_fun(boot[, valid, drop = FALSE], conf_type)
    z <- abs(sweep(sweep(g_boot, 2L, g_hat), 2L, se_g, "/"))
    crit <- stats::quantile(apply(z, 1L, max), probs = conf_level, type = 1, names = FALSE)
    if (!is.finite(crit)) {
      warning("bootstrap critical value is infinite (too many resamples at 0 or 1 on the ",
              conf_type, " scale); intervals set to [0, 1]", call. = FALSE)
    }
  }
  bounds <- .ci_bounds(estimate, se, crit, conf_type)
  bounds$lower[zero] <- bounds$upper[zero] <- NA_real_
  .warn_missing_intervals(times, bounds$lower)

  .ci_result(
    times, estimate, bounds$lower, bounds$upper,
    std_error = se,
    info = list(
      method = "Kaplan-Meier with nonparametric max-t bootstrap",
      interval = "simultaneous",
      conf_level = conf_level,
      conf_type = conf_type,
      critical_value = crit,
      B = B,
      n_times = k,
      n = n,
      n_events = sum(data$status)
    )
  )
}
