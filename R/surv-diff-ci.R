#' Confidence intervals for the difference between two survival curves
#'
#' Computes `S_1(t) - S_2(t)` for two independent groups at selected times,
#' using Kaplan-Meier estimates and Greenwood standard errors, with
#' normal-approximation confidence intervals.
#'
#' @inheritParams surv_ci
#' @param time Numeric vector of observed times, or a data frame with columns
#'   `time`, `status` and (optionally) `group`.
#' @param group Vector identifying the two groups, the same length as `time`.
#'   Converted with `as.factor()`, so the difference is first level minus
#'   second level (alphabetical for character vectors). Set the factor levels
#'   to control the order. If `NULL` and `time` is a data frame, its `group`
#'   column is used.
#' @param method Multiplicity adjustment across `times`: `"none"` (default,
#'   pointwise), `"bonferroni"`, or `"sidak"`.
#'
#' @return A data frame with columns `time`, `estimate` (the difference),
#'   `lower`, `upper`, `estimate_1`, `estimate_2` (the two group estimates),
#'   and `std_error` (of the difference). The `"ci"` attribute has `method`,
#'   `interval`, `conf_level`, `critical_value`, `groups` (the two group
#'   labels, in the order used), and the group sizes `n`.
#'
#' @details
#' Because the groups are independent, the variance of the difference is
#' `S_1^2 V_1 + S_2^2 V_2`, where `V_g` is group `g`'s Greenwood sum. The
#' interval is `estimate +/- z * std_error`, truncated to `[-1, 1]`. A time
#' that is out of range for either group (see [surv_ci()]) or where either
#' estimate is 0 gives `NA` with a warning.
#' Before the first observed failure in a group, its zero-width `[1, 1]`
#' interval can understate uncertainty about population survival, especially
#' in small samples; the difference interval inherits this limitation.
#'
#' @examples
#' set.seed(1)
#' dat <- data.frame(
#'   time = c(rexp(50, 1), rexp(50, 2)),
#'   status = rbinom(100, 1, 0.8),
#'   group = rep(c("control", "treatment"), each = 50)
#' )
#' surv_diff_ci(dat, times = c(0.25, 0.5, 1))
#' surv_diff_ci(dat$time, dat$status, dat$group, times = c(0.25, 0.5, 1),
#'              method = "bonferroni")
#'
#' @export
surv_diff_ci <- function(time, status = NULL, group = NULL, times, conf_level = 0.95,
                         method = c("none", "bonferroni", "sidak")) {
  method <- match.arg(method)
  if (is.data.frame(time) && is.null(group)) {
    if (!"group" %in% names(time)) {
      stop("group must be supplied, as a vector or as a group column in the data frame",
           call. = FALSE)
    }
    group <- time$group
  }
  data <- .surv_data(time, status)
  if (is.null(group) || length(group) != length(data$time) || anyNA(group)) {
    stop("group must be a vector with no missing values, the same length as time", call. = FALSE)
  }
  group <- droplevels(as.factor(group))
  if (nlevels(group) != 2L) stop("group must have exactly two distinct values", call. = FALSE)
  if (missing(times)) stop("times must be supplied", call. = FALSE)
  times <- .check_times(times)
  conf_level <- .check_conf_level(conf_level)

  labels <- levels(group)
  fits <- lapply(labels, function(lab) {
    keep <- group == lab
    .km_point(data$time[keep], data$status[keep], times)
  })
  estimate <- fits[[1]]$estimate - fits[[2]]$estimate
  se <- sqrt(fits[[1]]$se^2 + fits[[2]]$se^2)
  crit <- .joint_critical(method, conf_level, length(times))
  bounds <- .ci_bounds(estimate, se, crit, "plain", limits = c(-1, 1))
  .warn_missing_intervals(times, bounds$lower)

  .ci_result(
    times, estimate, bounds$lower, bounds$upper,
    estimate_1 = fits[[1]]$estimate,
    estimate_2 = fits[[2]]$estimate,
    std_error = se,
    info = list(
      method = paste0("Difference of Kaplan-Meier estimates with Greenwood variance, ",
                      method, " adjustment"),
      interval = if (method == "none") "pointwise" else "simultaneous",
      adjustment = method,
      conf_level = conf_level,
      conf_type = "plain",
      critical_value = crit,
      groups = labels,
      n = as.vector(table(group))
    )
  )
}
