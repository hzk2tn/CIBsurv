#' Pointwise confidence intervals for a survival curve
#'
#' Computes the Kaplan-Meier estimate at user-specified times with ordinary
#' pointwise confidence intervals based on Greenwood's variance formula.
#'
#' @param time Numeric vector of observed times (nonnegative), or a data frame
#'   with columns `time` and `status` (for example, the output of
#'   [sim_survival()]). If a data frame is given, leave `status` as `NULL`.
#' @param status Event indicator: 1 (or `TRUE`) for an event, 0 (or `FALSE`)
#'   for right censoring. Same length as `time`.
#' @param times Strictly increasing, nonnegative time points at which to
#'   compute the estimate and intervals.
#' @param conf_level Confidence level, strictly between 0 and 1.
#' @param conf_type Scale on which the normal approximation is applied:
#'   `"log-log"` (default), `"log"`, or `"plain"`. Bounds are mapped back to
#'   the survival scale and truncated to `[0, 1]`.
#'
#' @return A data frame with one row per element of `times` and columns
#'   `time`, `estimate`, `lower`, `upper`, and `std_error` (Greenwood standard
#'   error of the estimate on the survival scale). A `"ci"` attribute holds a
#'   list with `method`, `interval` (`"pointwise"`), `conf_level`,
#'   `conf_type`, `critical_value`, `n`, and `n_events`.
#'
#' @details
#' Before the first event time the estimate is 1 with zero variance, so the
#' interval is `[1, 1]`. This can understate uncertainty about population
#' survival, especially in small samples. Beyond the largest observed time the Kaplan-Meier
#' curve is undefined unless it has already reached 0; there the estimate and
#' bounds are `NA`. Where the estimate is 0 the Greenwood variance is infinite
#' and the bounds are `NA`. A warning lists any times returned as `NA`.
#'
#' The `"log-log"` interval is `S^(1/theta)` to `S^theta` with
#' `theta = exp(z * sigma / log(S))`, where `sigma^2` is the Greenwood sum.
#' The `"log"` and `"plain"` options match `survival::survfit()` with the
#' same `conf.type`.
#'
#' @examples
#' set.seed(1)
#' dat <- data.frame(time = rexp(50), status = rbinom(50, 1, 0.8))
#' surv_ci(dat, times = c(0.25, 0.5, 1))
#' surv_ci(dat$time, dat$status, times = c(0.25, 0.5, 1), conf_type = "plain")
#'
#' @export
surv_ci <- function(time, status = NULL, times, conf_level = 0.95,
                    conf_type = c("log-log", "log", "plain")) {
  conf_type <- match.arg(conf_type)
  data <- .surv_data(time, status)
  if (missing(times)) stop("times must be supplied", call. = FALSE)
  times <- .check_times(times)
  conf_level <- .check_conf_level(conf_level)

  fit <- .km_point(data$time, data$status, times)
  crit <- .joint_critical("none", conf_level, length(times))
  bounds <- .ci_bounds(fit$estimate, fit$se, crit, conf_type)
  .warn_missing_intervals(times, bounds$lower)

  .ci_result(
    times, fit$estimate, bounds$lower, bounds$upper,
    std_error = fit$se,
    info = list(
      method = "Kaplan-Meier with Greenwood variance",
      interval = "pointwise",
      conf_level = conf_level,
      conf_type = conf_type,
      critical_value = crit,
      n = length(data$time),
      n_events = sum(data$status)
    )
  )
}
